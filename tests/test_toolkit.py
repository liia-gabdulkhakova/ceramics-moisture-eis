import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from eis import Circuit, fit_circuit, DRT, lin_kk

F = np.geomspace(2e6, 2, 100)


def test_circuit_limits():
    c = Circuit("R-p(R,C)")
    z = c([10, 1000, 1e-6], np.array([1e-6, 1e9]))
    assert abs(z[0] - 1010) < 1e-3 and abs(z[1] - 10) < 1e-2


def test_cpe_names():
    assert Circuit("R-p(R,Q)-Q").names == ["R0", "R1", "Q2", "n2", "Q3", "n3"]


def test_fit_recovers_parameters():
    c = Circuit("R-p(R,Q)-p(R,Q)")
    p = [100, 5e4, 2e-9, 0.8, 1e5, 2e-7, 0.7]
    rng = np.random.default_rng(0)
    z = c(p, F)
    z = z + 0.005 * np.abs(z) * (rng.normal(size=F.size) + 1j * rng.normal(size=F.size))
    r = fit_circuit(c, F, z, [100, 3e4, 1e-9, 0.85, 1e5, 1e-7, 0.8])
    assert np.all(np.abs(r.params[1:] / p[1:] - 1) < 0.05)


def test_drt_peak_positions_and_areas():
    c = Circuit("R-p(R,C)-p(R,C)")
    p = [100, 2e4, 1e-10, 1e5, 1e-7]
    d = DRT(F, c(p, F), fit_L=False).fit(lam=1e-2)
    pk = sorted(d.peaks(), key=lambda x: x[0])
    assert len(pk) == 2
    for (tau, _, R), (t0, R0) in zip(pk, [(2e-6, 2e4), (1e-2, 1e5)]):
        assert abs(np.log10(tau / t0)) < 0.1
        assert abs(R / R0 - 1) < 0.05


def test_kk_residual_matches_noise():
    c = Circuit("R-p(R,C)-p(R,C)")
    rng = np.random.default_rng(1)
    z = c([100, 2e4, 1e-10, 1e5, 1e-7], F)
    z = z + 0.01 * np.abs(z) * (rng.normal(size=F.size) + 1j * rng.normal(size=F.size))
    r = lin_kk(F, z)
    assert np.std(np.r_[r["res_re"], r["res_im"]]) < 0.012
