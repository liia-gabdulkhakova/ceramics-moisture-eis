"""Linear Kramers–Kronig test (Schönleber, Klotz, Ivers-Tiffée, Electrochim. Acta 131 (2014) 20).

The spectrum is approximated by R_ohm + j*w*L + sum_k R_k / (1 + j*w*tau_k) with tau_k fixed and
log-spaced; the R_k are found by *linear* least squares.  Any KK-compliant (causal, linear, stable)
spectrum can be represented this way, so large residuals flag drift, non-linearity or noise.
M = 4 RC elements per decade of frequency.  (The original mu-criterion, c = 0.85, stopped too early on
our test spectra — at M = 9 for six decades, leaving 3-5 % residuals on 1 %-noise data; see
scripts/validate_synthetic.py.  With 4 per decade the residuals of clean synthetic data equal the noise
level.)  mu = 1 - sum|R_k<0| / sum|R_k>=0| is still reported as an over-fitting indicator.
"""
from __future__ import annotations
import numpy as np


def _design(f, taus):
    w = 2 * np.pi * f
    jw = 1j * w
    cols = [np.ones_like(jw), jw] + [1 / (1 + jw * t) for t in taus]
    return np.array(cols).T


def lin_kk(f, z, per_decade=4):
    f = np.asarray(f, float)
    z = np.asarray(z, complex)
    w = np.abs(z)
    tmin, tmax = 1 / (2 * np.pi * f.max()), 1 / (2 * np.pi * f.min())
    m = max(5, int(round(per_decade * np.log10(tmax / tmin))))
    for _ in [0]:
        taus = np.geomspace(tmin, tmax, m)
        A = _design(f, taus)
        A_w = np.vstack([(A / w[:, None]).real, (A / w[:, None]).imag])
        b_w = np.concatenate([(z / w).real, (z / w).imag])
        coef, *_ = np.linalg.lstsq(A_w, b_w, rcond=None)
        rk = coef[2:]
        pos, neg = rk[rk >= 0].sum(), -rk[rk < 0].sum()
        mu = 1 - neg / pos if pos > 0 else 0
        z_fit = A @ coef
        res = dict(m=m, mu=mu, z_fit=z_fit,
                   res_re=(z.real - z_fit.real) / w, res_im=(z.imag - z_fit.imag) / w)
    return res


def kk_mask(f, z, tol=0.05):
    """Boolean mask of points whose KK residual (both parts) is below `tol` of |Z|."""
    r = lin_kk(f, z)
    return (np.abs(r["res_re"]) < tol) & (np.abs(r["res_im"]) < tol), r


def valid_band(f, z, tol=0.05, run=3):
    """Longest contiguous frequency band without `run` consecutive points failing Lin-KK (> tol of |Z|).
    Insulating states hit the analyser's |Z| ceiling at low f and turn into noise; a few points at the very
    top of the range can be spoiled by cable inductance.  Isolated bad points inside the band are kept."""
    order = np.argsort(-f)
    keep = np.zeros(len(f), bool)
    r = lin_kk(f, z)
    for _ in range(2):          # second pass: re-test on the band found in the first pass
        bad = np.hypot(r["res_re"], r["res_im"]) > tol
        b = bad[np.argsort(-f[keep])] if keep.any() and _ else bad[order]
        idx = order[keep[order]] if keep.any() and _ else order
        # split at runs of >= `run` bad points
        segs, cur, i = [], [], 0
        while i < len(idx):
            if b[i:i + run].all() and len(b[i:i + run]) == run:
                if cur:
                    segs.append(cur)
                cur = []
                while i < len(idx) and b[i]:
                    i += 1
                continue
            cur.append(idx[i]); i += 1
        if cur:
            segs.append(cur)
        new = np.zeros(len(f), bool)
        if segs:
            new[max(segs, key=len)] = True
        keep = new
        if keep.sum() <= 10:
            return keep, None
        r_band = lin_kk(f[keep], z[keep])
        r = {k: v for k, v in r_band.items()}
        # map residuals back onto the band for the second pass
        full_re = np.full(len(f), 0.0); full_im = np.full(len(f), 0.0)
        full_re[keep] = r_band["res_re"]; full_im[keep] = r_band["res_im"]
        r = dict(r_band, res_re=full_re, res_im=full_im)
    r_band = lin_kk(f[keep], z[keep])
    return keep, r_band
