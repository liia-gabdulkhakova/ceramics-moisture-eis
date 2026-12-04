"""Arrhenius analysis of one ceramic pellet (sheet 'Лист1' of the sample log).

Input: total resistance and its two arcs (R1 ~ grain interior, R2 ~ grain boundary) at 20–300 °C,
geometric factor l/S = 0.428 cm^-1.  We fit  sigma*T = A exp(-Ea / kT)  above 150 °C, where the
plot is linear; below that an extra low-activation contribution (likely adsorbed water) dominates.
"""
import pathlib, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = pathlib.Path(__file__).resolve().parents[1]
d = np.genfromtxt(ROOT / "data/ceramic_pellet_arrhenius.csv", delimiter=",", names=True)
kB = 8.617333e-5
lS = 0.428
T = d["t_C"] + 273.15
out = {}
fig, ax = plt.subplots(figsize=(5.5, 4))
for col, lab, c in [("R_total_Ohm", "total", "k"), ("R1_Ohm", "arc 1 (bulk)", "#1f4e79"), ("R2_Ohm", "arc 2 (grain boundary)", "#c0392b")]:
    sig = lS / d[col]
    y = np.log10(sig * T)
    m = d["t_C"] >= 150
    (k, b), cov = np.polyfit(1000 / T[m], y[m], 1, cov=True)
    Ea = -k * 1000 * np.log(10) * kB
    dEa = np.sqrt(cov[0, 0]) * 1000 * np.log(10) * kB
    out[lab] = dict(Ea_eV=round(Ea, 3), Ea_err_eV=round(dEa, 3), sigma_20C_S_cm=float(sig[0]),
                    sigma_300C_S_cm=float(sig[-1]))
    ax.plot(1000 / T, np.log10(sig), "o", color=c, mfc="none" if col != "R_total_Ohm" else c,
            label=f"{lab}: Ea = {Ea:.2f} ± {dEa:.2f} eV")
    xx = np.linspace(1000 / T[m].max(), 1000 / T[m].min(), 10)
    ax.plot(xx, k * xx + b - np.log10(1000 / xx), "-", color=c, lw=0.8)
ax.set_xlabel("1000 / T, K⁻¹"); ax.set_ylabel("log σ, S/cm"); ax.legend(fontsize=8)
sec = ax.secondary_xaxis("top", functions=(lambda x: 1000 / x - 273.15, lambda t: 1000 / (t + 273.15)))
sec.set_xlabel("t, °C")
plt.tight_layout()
plt.savefig(ROOT / "figures/fig6_ceramic_arrhenius.png", dpi=150)
json.dump(out, open(ROOT / "results/ceramic_arrhenius.json", "w"), indent=1)
print(json.dumps(out, indent=1))
