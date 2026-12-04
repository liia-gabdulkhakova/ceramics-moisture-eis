"""Complex non-linear least-squares (CNLS) fitting of an equivalent circuit.

* parameters are fitted in log space (all physical values are positive), except CPE exponents n (bounded 0.3..1);
* residuals are modulus-weighted (Z_fit - Z)/|Z| for real and imaginary parts — the usual choice when |Z| spans decades;
* several random starts around the initial guess; the best one is kept;
* standard errors come from the Jacobian at the optimum (J^T J)^-1 * s^2.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
import warnings
from scipy.optimize import least_squares
from .circuits import Circuit


@dataclass
class FitResult:
    circuit: Circuit
    params: np.ndarray
    stderr: np.ndarray
    chi2: float           # mean squared relative residual
    f: np.ndarray
    z: np.ndarray

    def z_fit(self, f=None):
        return self.circuit(self.params, self.f if f is None else f)

    def table(self):
        return {n: (v, e) for n, v, e in zip(self.circuit.names, self.params, self.stderr)}

    def __str__(self):
        rows = [f"{n:>4} = {v:.4g} ± {e:.2g}" for n, (v, e) in self.table().items()]
        return f"{self.circuit.spec}  chi2={self.chi2:.2e}\n" + "\n".join(rows)


def _is_exp(name):
    return name.startswith("n")


def fit_circuit(circuit: Circuit, f, z, p0, n_starts=12, seed=0) -> FitResult:
    f = np.asarray(f, float)
    z = np.asarray(z, complex)
    names = circuit.names
    p0 = np.asarray(p0, float)
    exp_mask = np.array([_is_exp(n) for n in names])

    def to_x(p):
        x = np.where(exp_mask, p, np.log10(np.abs(p)))
        return x

    def to_p(x):
        return np.where(exp_mask, x, 10.0 ** x)

    # physical ranges: values 1e-15..1e12 (log10 space), CPE exponents 0.3..1
    lo = np.where(exp_mask, 0.3, -15.0)
    hi = np.where(exp_mask, 1.0, 12.0)

    def resid(x):
        d = (circuit(to_p(x), f) - z) / np.abs(z)
        return np.concatenate([d.real, d.imag])

    warnings.filterwarnings("ignore", category=RuntimeWarning)
    rng = np.random.default_rng(seed)
    best = None
    x0 = np.clip(to_x(p0), lo + 1e-9, hi - 1e-9)
    for k in range(n_starts):
        xs = x0 if k == 0 else np.clip(
            x0 + np.where(exp_mask, rng.normal(0, 0.08, x0.size), rng.normal(0, 0.7, x0.size)),
            lo + 1e-9, hi - 1e-9)
        try:
            r = least_squares(resid, xs, bounds=(lo, hi), x_scale="jac", max_nfev=4000)
        except Exception:
            continue
        if best is None or r.cost < best.cost:
            best = r
    x = best.x
    p = to_p(x)
    dof = max(1, 2 * f.size - x.size)
    s2 = 2 * best.cost / dof
    try:
        cov_x = np.linalg.pinv(best.jac.T @ best.jac) * s2
        sx = np.sqrt(np.clip(np.diag(cov_x), 0, None))
    except np.linalg.LinAlgError:
        sx = np.full_like(x, np.nan)
    # propagate log10 -> linear
    se = np.where(exp_mask, sx, p * np.log(10) * sx)
    return FitResult(circuit, p, se, 2 * best.cost / (2 * f.size), f, z)
