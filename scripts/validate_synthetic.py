"""Validate the toolkit on synthetic spectra with known answers before touching real data.

Case A: R0-p(R1,C1)-p(R2,C2), two well-separated arcs, 1 % noise  -> fit must recover R, C; DRT peaks at tau1, tau2 with areas R1, R2.
Case B: same but CPEs (n=0.8, 0.7) and arcs only one decade apart  -> harder; checks the DRT does not invent extra peaks.
Case C: case A with a drift added (non-KK)                          -> Lin-KK must flag it.
"""
import sys, pathlib, json
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from eis import Circuit, fit_circuit, DRT, lin_kk

rng = np.random.default_rng(1)
f = np.geomspace(2e6, 2, 100)
out = {}


def noisy(z, s):
    return z + s * np.abs(z) * (rng.normal(size=z.size) + 1j * rng.normal(size=z.size))


fig, ax = plt.subplots(2, 3, figsize=(14, 7.5))

# ---- A
cA = Circuit("R-p(R,C)-p(R,C)")
pA = [100, 2e4, 1e-10, 1e5, 1e-7]             # tau1 = 2 us, tau2 = 10 ms
zA = noisy(cA(pA, f), 0.01)
rA = fit_circuit(cA, f, zA, [50, 1e4, 1e-9, 1e4, 1e-6])
dA = DRT(f, zA, fit_L=False).fit(lam=1e-2)
dA.choose_lambda()
out["A"] = dict(true=pA, fit=rA.params.tolist(), rel_err=(rA.params / pA - 1).tolist(),
                lam=dA.lam, peaks=[(t, R) for t, _, R in dA.peaks()])
ax[0, 0].plot(zA.real, -zA.imag, ".", ms=3, label="data (1 % noise)")
ax[0, 0].plot(rA.z_fit().real, -rA.z_fit().imag, "-", label="CNLS fit")
ax[0, 0].plot(dA.z_fit.real, -dA.z_fit.imag, "--", label="DRT reconstruction")
ax[0, 0].set_title("A: two RC arcs"); ax[0, 0].set_aspect("equal"); ax[0, 0].legend(fontsize=8)
t, g = dA.gamma()
ax[1, 0].semilogx(t, g, label="recovered γ(τ)")
for tau, R in [(pA[1] * pA[2], pA[1]), (pA[3] * pA[4], pA[3])]:
    ax[1, 0].axvline(tau, color="k", ls=":", lw=1)
ax[1, 0].set_xlabel("τ, s"); ax[1, 0].set_ylabel("γ, Ω"); ax[1, 0].legend(fontsize=8)

# ---- B
cB = Circuit("R-p(R,Q)-p(R,Q)")
pB = [100, 5e4, 2e-9, 0.8, 1e5, 2e-7, 0.7]
zB = noisy(cB(pB, f), 0.01)
rB = fit_circuit(cB, f, zB, [100, 3e4, 1e-9, 0.85, 1e5, 1e-7, 0.8])
dB = DRT(f, zB, fit_L=False).fit(lam=1e-2)
out["B"] = dict(true=pB, fit=rB.params.tolist(), rel_err=(rB.params / pB - 1).tolist(),
                lam=dB.lam, peaks=[(t, R) for t, _, R in dB.peaks()], R_pol=dB.R_pol)
ax[0, 1].plot(zB.real, -zB.imag, ".", ms=3)
ax[0, 1].plot(rB.z_fit().real, -rB.z_fit().imag, "-")
ax[0, 1].plot(dB.z_fit.real, -dB.z_fit.imag, "--")
ax[0, 1].set_title("B: two CPE arcs, overlapping"); ax[0, 1].set_aspect("equal")
t, g = dB.gamma()
ax[1, 1].semilogx(t, g)
for R, Q, n in [(pB[1], pB[2], pB[3]), (pB[4], pB[5], pB[6])]:
    ax[1, 1].axvline((R * Q) ** (1 / n), color="k", ls=":", lw=1)
ax[1, 1].set_xlabel("τ, s")

# ---- C: KK test
zC_ok = zA
drift = np.linspace(0, 0.3, f.size) ** 2 * np.abs(zA)    # slow drift during the low-f sweep
zC = zA + drift
k_ok, k_bad = lin_kk(f, zC_ok), lin_kk(f, zC)
out["C"] = dict(rms_res_clean=float(np.std(np.r_[k_ok["res_re"], k_ok["res_im"]])),
                rms_res_drift=float(np.std(np.r_[k_bad["res_re"], k_bad["res_im"]])),
                m=k_ok["m"])
ax[0, 2].semilogx(f, 100 * k_ok["res_re"], ".", ms=3, label="Re, clean")
ax[0, 2].semilogx(f, 100 * k_ok["res_im"], ".", ms=3, label="Im, clean")
ax[0, 2].semilogx(f, 100 * k_bad["res_re"], "x", ms=3, label="Re, drifting")
ax[0, 2].semilogx(f, 100 * k_bad["res_im"], "x", ms=3, label="Im, drifting")
ax[0, 2].set_title("C: Lin-KK residuals, %"); ax[0, 2].legend(fontsize=8); ax[0, 2].set_xlabel("f, Hz")
g, s = dA.lambda_scan
ax[1, 2].loglog(g, s, "o-", ms=3); ax[1, 2].axvline(dA.lam, color="r")
ax[1, 2].set_title("re/im cross-validation (case A)"); ax[1, 2].set_xlabel("λ")
plt.tight_layout()
root = pathlib.Path(__file__).resolve().parents[1]
plt.savefig(root / "figures/validation_synthetic.png", dpi=130)
(root / "results").mkdir(exist_ok=True)
json.dump(out, open(root / "results/validation_synthetic.json", "w"), indent=1, default=float)
for k, v in out.items():
    print(k, json.dumps(v, default=lambda x: float(x))[:600])
