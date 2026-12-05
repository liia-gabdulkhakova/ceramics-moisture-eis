"""Distribution of relaxation times (DRT) by Tikhonov regularisation.

Model:  Z(f) = R_inf + j*2*pi*f*L + ∫ gamma(ln tau) / (1 + j*2*pi*f*tau) d ln tau,   gamma >= 0.
gamma is expanded in Gaussian radial basis functions centred on a log-spaced tau grid
(as in Wan, Saccoccio, Chen, Ciucci, Electrochim. Acta 184 (2015) 483).  The coefficients are found by
non-negative least squares with a second-derivative penalty  lambda * ||D2 x||^2.

lambda is fixed (default 1e-2) for the measured spectra; see scripts/lambda_selection.py and the README.
Two automatic rules are implemented and work on synthetic data, but not on these measurements:
  * choose_lambda: real/imaginary cross-validation of Saccoccio et al. (Electrochim. Acta 147 (2014) 470) --
    the DRT is fitted to Re Z only and to Im Z only and the two reconstructions must agree; the largest
    lambda whose score is within 2x of the minimum is taken;
  * choose_lambda_gcv: generalised cross-validation.
"""
from __future__ import annotations
import numpy as np
from scipy.optimize import nnls


def _basis(f, ln_tau, eps):
    """Matrix A[i,k] = ∫ phi_k(y) / (1 + j w_i e^y) dy, phi_k = exp(-(eps (y - y_k))^2)."""
    w = 2 * np.pi * np.asarray(f, float)
    y = np.linspace(ln_tau.min() - 6 / eps, ln_tau.max() + 6 / eps, 3000)
    dy = y[1] - y[0]
    kern = 1.0 / (1 + 1j * np.outer(w, np.exp(y)))                    # (nf, ny)
    phi = np.exp(-(eps * (y[None, :] - ln_tau[:, None])) ** 2)        # (nk, ny)
    return kern @ phi.T * dy                                          # (nf, nk)


class DRT:
    cv_tol = 2.0

    def __init__(self, f, z, n_tau=None, fit_L=True, ppd=10):
        self.f = np.asarray(f, float)
        self.z = np.asarray(z, complex)
        lo = np.log(1 / (2 * np.pi * self.f.max())) - 1.0
        hi = np.log(1 / (2 * np.pi * self.f.min())) + 1.0
        n = n_tau or int((hi - lo) / np.log(10) * ppd)
        self.ln_tau = np.linspace(lo, hi, n)
        dlt = self.ln_tau[1] - self.ln_tau[0]
        self.eps = 1.0 / dlt                     # FWHM ~ 1.7 grid steps
        self.A = _basis(self.f, self.ln_tau, self.eps)
        self.fit_L = fit_L
        k = n
        D = np.zeros((k - 2, k))
        for i in range(k - 2):
            D[i, i:i + 3] = [1, -2, 1]
        self.D = D
        self.wt = 1 / np.abs(self.z)

    def _full_matrix(self, part):
        nf, k = self.A.shape
        jw = 1j * 2 * np.pi * self.f
        cols = [np.ones(nf, complex)]           # R_inf
        if self.fit_L:
            cols.append(jw * 1e-6)              # L scaled to keep columns comparable
        M = np.hstack([np.array(cols).T, self.A])
        W = self.wt[:, None]
        if part == "re":
            return (M * W).real, (self.z * self.wt).real
        if part == "im":
            return (M * W).imag, (self.z * self.wt).imag
        return np.vstack([(M * W).real, (M * W).imag]), np.concatenate([(self.z * self.wt).real,
                                                                        (self.z * self.wt).imag])

    def _solve(self, lam, part="both"):
        M, b = self._full_matrix(part)
        nx = M.shape[1]
        nh = nx - self.A.shape[1]
        P = np.zeros((self.D.shape[0], nx))
        P[:, nh:] = self.D
        # scale: penalise relative to typical gamma amplitude (|Z| scale)
        s = np.median(np.abs(self.z))
        Ms = M.copy()
        Ms[:, nh:] *= s
        Ms[:, 0] *= s
        if self.fit_L:
            Ms[:, 1] *= s
        Ma = np.vstack([Ms, np.sqrt(lam) * P])
        ba = np.concatenate([b, np.zeros(P.shape[0])])
        # R_inf and L may be of either sign for L; allow sign of L by duplicating column
        if self.fit_L:
            Ma = np.hstack([Ma, -Ma[:, 1:2]])
        x, _ = nnls(Ma, ba, maxiter=20 * Ma.shape[1])
        if self.fit_L:
            x[1] -= x[-1]
            x = x[:-1]
        x *= s
        return x

    def _predict(self, x):
        nh = 2 if self.fit_L else 1
        z = x[0] + self.A @ x[nh:]
        if self.fit_L:
            z = z + 1j * 2 * np.pi * self.f * 1e-6 * x[1]
        return z

    def choose_lambda(self, grid=None):
        grid = np.geomspace(1e-6, 1e1, 29) if grid is None else grid
        scores = []
        for lam in grid:
            xr, xi = self._solve(lam, "re"), self._solve(lam, "im")
            # Re Z cannot see L and Im Z cannot see R_inf: borrow each from the other fit
            xi[0] = xr[0]
            if self.fit_L:
                xr[1] = xi[1]
            zr, zi = self._predict(xr), self._predict(xi)
            e = np.sum((np.abs(zr - zi) * self.wt) ** 2)
            scores.append(e)
        scores = np.array(scores)
        self.lambda_scan = (grid, scores)
        # The score is often flat at small lambda, where gamma starts to oscillate.  Take the
        # *largest* lambda whose score is within a factor `tol` of the minimum (smoothest
        # solution that is still statistically as good) — analogous to the one-standard-error rule.
        ok = np.where(scores <= self.cv_tol * scores.min())[0]
        return grid[ok.max()]

    def _scaled_system(self):
        M, b = self._full_matrix("both")
        nh = M.shape[1] - self.A.shape[1]
        s = np.median(np.abs(self.z))
        Ms = M.copy()
        Ms[:, :] *= s
        P = np.zeros((self.D.shape[0], M.shape[1]))
        P[:, nh:] = self.D
        return Ms, b, P

    def choose_lambda_gcv(self, grid=None):
        """Generalised cross-validation (Wahba) on the unconstrained Tikhonov problem."""
        grid = np.geomspace(1e-6, 1e2, 33) if grid is None else grid
        M, b, P = self._scaled_system()
        n = len(b)
        MtM, PtP, Mtb = M.T @ M, P.T @ P, M.T @ b
        scores = []
        for lam in grid:
            Ainv = np.linalg.pinv(MtM + lam * PtP)
            x = Ainv @ Mtb
            r = b - M @ x
            tr = n - np.trace(M @ Ainv @ M.T)
            scores.append(n * (r @ r) / tr ** 2)
        scores = np.array(scores)
        self.gcv_scan = (grid, scores)
        return grid[int(np.argmin(scores))]

    def fit(self, lam=1e-2, method=None):
        """Fit with a fixed lambda (default 1e-2); pass lam=None and method="gcv" or "reim" to choose it
        automatically."""
        if lam is None:
            lam = self.choose_lambda_gcv() if method == "gcv" else self.choose_lambda()
        self.lam = lam
        x = self._solve(self.lam)
        nh = 2 if self.fit_L else 1
        self.R_inf = x[0]
        self.L = x[1] * 1e-6 if self.fit_L else 0.0
        self.coef = x[nh:]
        self.z_fit = self._predict(x)
        return self

    def gamma(self, n=600):
        y = np.linspace(self.ln_tau.min(), self.ln_tau.max(), n)
        g = (np.exp(-(self.eps * (y[:, None] - self.ln_tau[None, :])) ** 2) @ self.coef)
        return np.exp(y), g

    def peaks(self, min_frac=0.03):
        """Peaks of gamma: (tau, f_peak = 1/(2 pi tau), R = area under the peak between minima)."""
        tau, g = self.gamma()
        y = np.log(tau)
        dy = y[1] - y[0]
        mx = [i for i in range(1, len(g) - 1) if g[i] > g[i - 1] and g[i] >= g[i + 1]]
        mn = [0] + [i for i in range(1, len(g) - 1) if g[i] < g[i - 1] and g[i] <= g[i + 1]] + [len(g) - 1]
        out = []
        for i in mx:
            a = max(m for m in mn if m < i)
            b = min(m for m in mn if m > i)
            R = g[a:b + 1].sum() * dy
            out.append((tau[i], 1 / (2 * np.pi * tau[i]), R))
        tot = sum(p[2] for p in out) or 1
        return [p for p in out if p[2] / tot >= min_frac]

    def robust_peaks(self, lams=(1e-3, 1e-2, 1e-1), tol_dec=0.3, f_edge=None, min_frac=0.05):
        """Peaks that survive a 100x change of lambda (within `tol_dec` decades of frequency).
        Peaks within half a decade of the lowest measured frequency are dropped: there gamma is
        dominated by the capacitive tail that a DRT cannot represent (window-edge artefact)."""
        f_edge = self.f.min() * 10 ** 0.5 if f_edge is None else f_edge
        runs = []
        for lam in lams:
            d = DRT(self.f, self.z, fit_L=self.fit_L).fit(lam=lam)
            runs.append([(fp, R) for _, fp, R in d.peaks(min_frac) if fp > f_edge])
        out = []
        for fp, R in runs[len(runs) // 2]:
            if all(any(abs(np.log10(fp / q)) < tol_dec for q, _ in r) for r in runs):
                out.append((fp, R))
        return out

    @property
    def R_pol(self):
        tau, g = self.gamma()
        return np.trapezoid(g, np.log(tau))
