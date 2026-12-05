"""Full analysis of the four solid-electrolyte ceramic pellets (Local_02 … Local_05) under CO2 pressure cycling.

For every spectrum:
  1. Lin-KK test -> widest valid frequency window (insulating states leave the analyser's range at low f,
     and a few points at the top of the range carry cable artefacts);
  2. model-free descriptors: |Z| at 1 MHz / 1 kHz / 10 Hz, effective capacitance at 2 MHz;
  3. DRT inside the valid band;
  4. for the conducting ("released") states, a CNLS fit of a film model  R0 - (R_film || Q_film) - Q_lf.
Outputs go to results/ and figures/.
"""
import sys, glob, pathlib, csv, json
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from eis import Circuit, fit_circuit, DRT
from eis.kk import valid_window
from eis.io import load
from eis.protocol import STEPS, step_of, repeat_of

LAM = 1e-2   # DRT regularisation; robustness checked over 1e-3 … 1e-1 (see README)
SENSORS = ["Local_02", "Local_03", "Local_04", "Local_05"]
COL = {0: "#1f4e79", 1: "#2e86c1", 2: "#c0392b", 3: "#e67e22", 4: "#8e44ad", 5: "#7f8c8d"}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
(ROOT / "results").mkdir(exist_ok=True)
(ROOT / "figures").mkdir(exist_ok=True)


def at(f, z, keep, f0):
    """|Z| at f0 by log-interpolation, NaN if f0 is outside the KK-valid band."""
    if not keep.any() or f0 < f[keep].min() * 0.99 or f0 > f[keep].max() * 1.01:
        return np.nan
    o = np.argsort(f[keep])
    return float(10 ** np.interp(np.log10(f0), np.log10(f[keep][o]), np.log10(np.abs(z[keep][o]))))


rows, spectra = [], {}
for s in SENSORS:
    for p in sorted(glob.glob(str(ROOT / f"data/raw/{s}__*.csv"))):
        label = pathlib.Path(p).stem.split("__")[1]
        f, z = load(p)
        keep, kk = valid_window(f, z)
        st = step_of(label)
        y1 = 1 / z[np.argmax(f)]
        row = dict(sensor=s, label=label, step=st, step_name=STEPS[st][0], repeat=repeat_of(label),
                   n_points=len(f), n_valid=int(keep.sum()),
                   f_valid_min_Hz=float(f[keep].min()) if keep.any() else np.nan,
                   kk_rms_pct=float(100 * np.std(np.r_[kk["res_re"], kk["res_im"]])) if kk else np.nan,
                   Z_1MHz=at(f, z, keep, 1e6), Z_1kHz=at(f, z, keep, 1e3), Z_10Hz=at(f, z, keep, 10),
                   # capacitance from the 2 MHz point, only where the response is capacitive (phase < -70°)
                   C_2MHz_pF=float(y1.imag / (2 * np.pi * f.max()) * 1e12)
                   if np.degrees(np.angle(z[np.argmax(f)])) < -70 else np.nan)
        if keep.sum() >= 40:
            d = DRT(f[keep], z[keep]).fit(lam=LAM)
            row["drt_lambda"] = d.lam
            row["drt_Rpol"] = d.R_pol
            row["drt_robust_peaks_Hz"] = ";".join(f"{fp:.3g}" for fp, _ in d.robust_peaks())
            spectra[(s, label)] = (f, z, keep, d)
        else:
            spectra[(s, label)] = (f, z, keep, None)
        rows.append(row)

# ---- film-model fits for the conducting states of Local_04 / Local_05 (clean, full band)
film = Circuit("R-p(R,Q)-Q")
fits = []
for (s, label), (f, z, keep, d) in spectra.items():
    if s in ("Local_04", "Local_05") and step_of(label) in (2, 3, 4) and keep.sum() >= 80:
        r = fit_circuit(film, f[keep], z[keep], [10, 1e4, 1e-9, 0.8, 1e-5, 0.45], n_starts=20)
        t = r.table()
        fits.append(dict(sensor=s, label=label, step=step_of(label), chi2=r.chi2,
                         R_film=t["R1"][0], R_film_err=t["R1"][1], Q_film=t["Q2"][0], n_film=t["n2"][0],
                         Q_lf=t["Q3"][0], n_lf=t["n3"][0], n_lf_err=t["n3"][1]))
        spectra[(s, label)] += (r,)

with open(ROOT / "results/summary.csv", "w", newline="") as fh:
    keys = sorted({k for r in rows for k in r}, key=lambda k: list(rows[0]).index(k) if k in rows[0] else 99)
    w = csv.DictWriter(fh, fieldnames=keys)
    w.writeheader()
    w.writerows(sorted(rows, key=lambda r: (r["sensor"], r["step"], r["repeat"])))
with open(ROOT / "results/film_fits.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(fits[0]))
    w.writeheader()
    w.writerows(sorted(fits, key=lambda r: (r["sensor"], r["step"])))

# ============================ figures ===================================
# Fig 1: response through the protocol
fig, axes = plt.subplots(1, 4, figsize=(13, 3.6), sharey=True)
for ax, s in zip(axes, SENSORS):
    rs = [r for r in rows if r["sensor"] == s and r["step"] < 5]
    dry = [r for r in rows if r["sensor"] == s and r["step"] == 5]
    for key, mk, lab in [("Z_1kHz", "o", "|Z| at 1 kHz"), ("Z_10Hz", "s", "|Z| at 10 Hz")]:
        xs = [r["step"] + 0.08 * (r["repeat"] % 3) for r in rs]
        ax.semilogy(xs, [r[key] for r in rs], mk, mfc="none" if mk == "s" else None, label=lab,
                    color="#1f4e79" if mk == "o" else "#c0392b")
        if dry:
            v = [r[key] for r in dry]
            ax.semilogy(5 + np.linspace(0, 0.6, len(v)), v, mk, ms=3, color="#7f8c8d",
                        mfc="none" if mk == "s" else None)
    # mark states where 1 kHz is outside the valid window (analyser ceiling)
    for r in rs + dry:
        if np.isnan(r["Z_1kHz"]):
            x = (r["step"] if r["step"] < 5 else 5.3) + 0.08 * (r["repeat"] % 3)
            ax.plot(x, 1.2e7, "^", color="0.45", ms=6)
    ax.set_xlim(-0.4, 5.9)
    ax.set_xticks(range(6))
    ax.set_xticklabels(["air", "+CO2\n4 atm", "release\n1 atm", "+CO2\n4 atm", "release\n1 atm", "dry\nair"], fontsize=7)
    ax.set_title(s)
    for x in (2, 4):
        ax.axvspan(x - 0.35, x + 0.35, color="#c0392b", alpha=0.06)
axes[0].set_ylabel("|Z|, Ω")
axes[0].legend(fontsize=7, loc="lower left")
axes[0].set_ylim(30, 4e7)
fig.text(0.5, -0.04, "▲ = 1 kHz outside the Lin-KK-valid window (analyser limit for insulating states; drift for Local_03). Missing 10 Hz points: same reasons. Shaded: steps right after pressure release.",
         ha="center", fontsize=8, color="0.35")
plt.tight_layout()
plt.savefig(ROOT / "figures/fig1_protocol_response.png", dpi=150, bbox_inches="tight")
plt.close()

# Fig 2: Bode for every step, one panel per sensor
fig, axes = plt.subplots(2, 4, figsize=(14, 6), sharex=True)
for j, s in enumerate(SENSORS):
    for (ss, label), (f, z, keep, d, *_) in spectra.items():
        if ss != s:
            continue
        st = step_of(label)
        if st == 5 and repeat_of(label) not in (1,):
            continue
        lw = 1.4 if repeat_of(label) in (1,) else 0.7
        axes[0, j].loglog(f[keep], np.abs(z[keep]), color=COL[st], lw=lw, label=STEPS[st][0])
        axes[0, j].loglog(f[~keep], np.abs(z[~keep]), ".", color=COL[st], ms=1.5, alpha=0.4)
        axes[1, j].semilogx(f[keep], np.degrees(np.angle(z[keep])), color=COL[st], lw=lw)
    axes[0, j].set_title(s)
    axes[1, j].set_xlabel("f, Hz")
    axes[1, j].set_ylim(-95, 5)
h, l = axes[0, 0].get_legend_handles_labels()
uniq = dict(zip(l, h))
axes[0, 0].legend(uniq.values(), uniq.keys(), fontsize=7)
axes[0, 0].set_ylabel("|Z|, Ω  (dots: outside KK-valid band)")
axes[1, 0].set_ylabel("phase, °")
plt.tight_layout()
plt.savefig(ROOT / "figures/fig2_bode_all.png", dpi=150)
plt.close()

# Fig 3: DRT of the conducting states (Local_04, Local_05) and of air states (Local_02)
fig, axes = plt.subplots(1, 3, figsize=(13, 3.8))
for ax, s, steps in [(axes[0], "Local_02", (0, 1)), (axes[1], "Local_04", (2, 3)), (axes[2], "Local_05", (2, 3))]:
    for (ss, label), (f, z, keep, d, *_) in spectra.items():
        if ss != s or step_of(label) not in steps or d is None:
            continue
        tau, g = d.gamma()
        ax.semilogx(1 / (2 * np.pi * tau), g, color=COL[step_of(label)],
                    lw=1.4 if repeat_of(label) == 1 else 0.8, label=STEPS[step_of(label)][3])
    ax.set_title(s)
    ax.axvspan(0.5, 3, color="0.85", alpha=0.5, lw=0)
    ax.text(1.2, ax.get_ylim()[1] * 0.92, "window\nedge", fontsize=7, color="0.4", ha="center", va="top")
    ax.set_xlabel("relaxation frequency 1/(2πτ), Hz")
    h, l = ax.get_legend_handles_labels()
    u = dict(zip(l, h))
    ax.legend(u.values(), u.keys(), fontsize=7)
axes[0].set_ylabel("γ, Ω")
plt.tight_layout()
plt.savefig(ROOT / "figures/fig3_drt.png", dpi=150)
plt.close()

# Fig 4: one fitted spectrum, Nyquist + residuals
key = ("Local_05", "Res_P_Local_N05")
f, z, keep, d, r = spectra[key]
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
ax[0].plot(z.real / 1e3, -z.imag / 1e3, "o", ms=3, mfc="none", label="measured")
zf = r.z_fit()
ax[0].plot(zf.real / 1e3, -zf.imag / 1e3, "-", label="R0 – (R_film‖Q_film) – Q_lf")
ax[0].set_aspect("equal")
ax[0].set_xlabel("Z′, kΩ"); ax[0].set_ylabel("−Z″, kΩ"); ax[0].legend(fontsize=8)
ax[0].set_title("Local_05 after first release (1 atm, 75 % CO2)")
res = (zf - z[keep]) / np.abs(z[keep])
ax[1].semilogx(f[keep], 100 * res.real, ".", label="Re")
ax[1].semilogx(f[keep], 100 * res.imag, ".", label="Im")
ax[1].set_xlabel("f, Hz"); ax[1].set_ylabel("fit residual, % of |Z|"); ax[1].legend(fontsize=8)
plt.tight_layout()
plt.savefig(ROOT / "figures/fig4_fit_example.png", dpi=150)
plt.close()

# Fig 5: drying series of Local_02
dry = sorted([r for r in rows if r["sensor"] == "Local_02" and r["step"] == 5], key=lambda r: r["label"])
first = [r for r in rows if r["sensor"] == "Local_02" and r["step"] == 0][0]
fig, ax = plt.subplots(figsize=(5.5, 3.4))
ax.plot(range(1, len(dry) + 1), [r["Z_1kHz"] / 1e3 for r in dry], "o-", color="#7f8c8d", label="dry air, |Z| at 1 kHz")
ax.axhline(first["Z_1kHz"] / 1e3, color="#1f4e79", ls="--", label="initial ambient air")
ax.set_xlabel("spectrum # in the drying series"); ax.set_ylabel("kΩ"); ax.legend(fontsize=8)
ax.set_title("Local_02: recovery over P4O10")
plt.tight_layout()
plt.savefig(ROOT / "figures/fig5_drying_local02.png", dpi=150)
plt.close()

# ---- console summary
for s in SENSORS:
    print(s)
    for r in sorted([r for r in rows if r["sensor"] == s and r["step"] < 5], key=lambda r: (r["step"], r["repeat"])):
        print(f"  {r['step_name']:10s} {r['label'][:38]:38s} 1kHz={r['Z_1kHz']:9.3g} 10Hz={r['Z_10Hz']:9.3g} "
              f"C2MHz={r['C_2MHz_pF']:6.1f}pF fmin={r['f_valid_min_Hz']:8.3g} kk={r['kk_rms_pct']:.1f}%")
for r in sorted(fits, key=lambda r: (r["sensor"], r["step"])):
    print(f"{r['sensor']} {r['label'][:30]:30s} R_film={r['R_film']:.3g}±{r['R_film_err']:.1g} n_film={r['n_film']:.2f} "
          f"n_lf={r['n_lf']:.2f}±{r['n_lf_err']:.2f} chi2={r['chi2']:.1e}")
