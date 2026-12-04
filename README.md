# Moisture, not CO₂: what drives the impedance of solid-electrolyte ceramics under CO₂ pressure cycling

*An EIS + DRT study of four ceramic pellets: Kramers–Kronig validation, distribution of relaxation times, equivalent-circuit fits.*

**Author:** Liia Gabdulkhakova · measurements: my own, made in the lab; analysis code: this repository

Four ceramic pellets (`Local_02` … `Local_05`) from the solid-electrolyte series in our sample log, kept in a holder inside a closed plastic container, were measured at room temperature (March 2025) as part of the lab's study of how moisture affects these ceramics. They went through the same sequence of gas steps,
with one spectrum (2 MHz → 2 Hz, 100 points) at every step:

| step | condition |
|---|---|
| 0 | ambient air, 1 atm |
| 1 | + 3 atm CO₂ → 4 atm total, 75 % CO₂ |
| 2 | pressure released to 1 atm (75 % CO₂) |
| 3 | + 3 atm CO₂ again → 4 atm, 94 % CO₂ |
| 4 | released to 1 atm (94 % CO₂) |
| 5 | ambient air over P₄O₁₀ (desiccant), repeated spectra while drying |

65 spectra in total. The protocol above is decoded from the header rows of the original lab spreadsheets
(pressure and CO₂ fraction are written there for every spectrum); which composition each `Local_N` pellet has was not recorded
with the data (identifying them was left as a separate task in the lab), so the analysis below relies only on what the spectra themselves show.

The question: **is the response caused by CO₂, or by something else that happens in the chamber?**

## Main result

![protocol response](figures/fig1_protocol_response.png)

* **Adding CO₂ at constant total pressure barely changes anything.** Step 0 → 1: −9 % at 1 kHz for `Local_02`, +2 % for `Local_03`;
  `Local_04`/`Local_05` stay insulating — a pure ~24 pF capacitor, their resistance is beyond the analyser's range.
* **The big change happens when the pressure is released.** Step 1 → 2: |Z| at 1 kHz falls ×510 (`Local_02`), ×2 (`Local_03`)
  and ≈×600 for `Local_04`/`Local_05`, which turn from insulators into ~10 kΩ conductors (their resistance falls by far more than |Z|, which in air is limited by the capacitance).
* **Re-pressurising partly reverses it, releasing again repeats it.** Step 2 → 3: +14…+41 %; step 3 → 4: −40…−93 % (`Local_02` stays at ~180 Ω throughout).
* **The high-frequency capacitance doubles** in the released state: 22 → 39 pF (`Local_03`), 24 → 44 pF (`Local_05`).
  A thin layer with high permittivity has appeared between the electrodes.
* **Drying over P₄O₁₀ restores the insulating state** (`Local_02`: 177 Ω → 140–175 kΩ, even above the initial 90 kΩ in humid air).

**Interpretation (a hypothesis, not proven by these data):** fast decompression cools the gas adiabatically
and water condenses on the pellets. A rough check that this is possible: room air at 25 °C and 30–50 % RH has a water
partial pressure of 1–1.6 kPa; after release to 1 atm with ¾ of the gas being CO₂ it is 0.25–0.4 kPa, i.e. a frost point of
about −10…−5 °C, while an ideal adiabatic expansion 4 → 1 atm would cool the gas to ≈ 210 K. Even a small fraction of that
cooling, or the cold walls after release, crosses the frost point.
The condensed film — with CO₂ dissolved in it — carries ionic current and raises the capacitance (ε of water ≈ 80);
compression heats the gas and partly evaporates it. In other words, in this protocol the sensors mostly respond to
**condensed moisture triggered by pressure steps**, not to CO₂ partial pressure.

This fits what we saw earlier on Ag₃Sc₂(VO₄)₃ ceramic: after years of drying, the low-frequency (grain-boundary) arc changed
by orders of magnitude with humidity while the bulk arc changed less than two-fold, and the pellet had still not reached
equilibrium with room air after two days (Krashuk, Gabdulkhakova, Solovyev, MIPT conference abstracts, 2025).

**The experiment that would test it:** repeat the same pressure cycle with dry N₂ (no CO₂) and with humid N₂,
log chamber temperature and humidity, and record |Z|(1 kHz) continuously during the release.

## Method

All code is in `eis/` (≈400 lines, numpy + scipy only) and was checked on synthetic spectra before touching real data
(`scripts/validate_synthetic.py`, `tests/`).

| step | what | why |
|---|---|---|
| Lin-KK test | linear Kramers–Kronig fit, 4 RC elements per decade (Schönleber et al., 2014) | finds the frequency band where the data are causal and stable; insulating states leave the analyser range at low f and become noise |
| model-free descriptors | |Z| at 1 MHz / 1 kHz / 10 Hz, C at 2 MHz | comparable for all states, no model assumptions |
| DRT | Tikhonov regularisation with Gaussian basis + NNLS, λ = 10⁻²; only peaks that survive a 100× change of λ (10⁻³…10⁻¹) are reported | separates processes by time constant without choosing a circuit |
| CNLS fit | `R0 – (R_film ‖ Q_film) – Q_lf`, modulus weighting, multistart, Jacobian errors | quantifies the film in the conducting states |

**Validation on synthetic data** (`figures/validation_synthetic.png`):
two RC arcs with 1 % noise → fitted R and C within 0.5 %; DRT peaks at the true τ (2.05 µs vs 2 µs, 10.7 ms vs 10 ms)
with areas within 3.5 % (10 % for two strongly overlapping CPE arcs); Lin-KK residual 0.9 % (= the noise), rising to 1.5 % when drift is added.
One finding along the way: the usual µ-criterion for choosing the number of KK elements stopped too early
(9 elements, 3–5 % residuals on 1 %-noise data), so a fixed density of 4 per decade is used instead.

**Choosing λ for the DRT.** Both automatic rules I implemented — real/imaginary cross-validation (Saccoccio et al., 2014) and
generalised cross-validation — work on synthetic data but fail on these measurements: the first jumped to the edge of the
search range for 13 of 36 spectra, the second picked λ ≈ 10⁻⁶ and produced spurious peaks. The reason is that real errors are
not white noise (drift, the capacitive tail at low f). So λ is fixed at 10⁻², and a peak is reported only if it stays within
0.3 decade when λ changes 100-fold. Peaks within half a decade of the lowest frequency are discarded as window-edge artefacts.

![bode](figures/fig2_bode_all.png)

**DRT** of the conducting states shows one robust high-frequency process (film: 2.5–3.4×10⁵ Hz for `Local_05`) and a
large low-frequency contribution at the edge of the window (electrode polarisation). The fitted low-frequency CPE exponent is
n ≈ 0.44–0.53, close to the 0.5 of diffusion, which is consistent with ionic transport in a liquid-like film.

![drt](figures/fig3_drt.png)

| sensor | state | R_film, kΩ | n_film | n_lf |
|---|---|---|---|---|
| Local_04 | released, 75 % CO₂ | 3.4 ± 0.1 / 3.3 ± 0.1 | 0.70 / 0.72 | 0.53 / 0.52 |
| Local_04 | 4 atm, 94 % CO₂ | 5.6 ± 0.2 / 6.3 ± 0.2 | 0.70 / 0.67 | 0.49 / 0.56 |
| Local_05 | released, 75 % CO₂ | 9.66 ± 0.06 / 9.61 ± 0.06 | 0.82 | 0.44 |
| Local_05 | 4 atm, 94 % CO₂ | 10.3 ± 0.1 / 10.0 ± 0.1 | 0.82 / 0.83 | 0.36 / 0.33 |

The simple model leaves systematic residuals: ±4 % for `Local_05` (`figures/fig4_fit_example.png`), ~8 % rms for `Local_04`, so the `Local_04` values are indicative; a second film arc lowers χ² five-fold
but its parameters become uncertain (±20–30 %), so the simple model is reported.

## Limits — what these data cannot say

* In air, `Local_04`/`Local_05` are above the analyser's range below ~10 kHz; for them only the capacitance is reliable.
* `Local_03` drifts: two spectra in the same CO₂ step differ by 60 % at 1 kHz.
* Each step has one or two spectra, so there are no error bars between repeats beyond that.
* The condensation mechanism is inferred, not measured — there was no temperature or humidity logging.

## Bonus: activation energy of a ceramic pellet

From the Arrhenius table in the lab sample log (two arcs, 20–300 °C, l/S = 0.428 cm⁻¹; resistances read from Nyquist plots
to 2 significant figures). Fit above 150 °C:
bulk arc **0.32 ± 0.01 eV**, grain-boundary arc **0.50 ± 0.04 eV**, total **0.41 ± 0.02 eV**.
Below 150 °C the slope flattens — probably adsorbed water, the same theme as above.
(The grain-boundary "conductivity" uses the pellet geometry, so it is an apparent value, not a specific one.)

![arrhenius](figures/fig6_ceramic_arrhenius.png)

## Reproduce

```bash
pip install -r requirements.txt
python scripts/validate_synthetic.py   # checks on synthetic spectra
python scripts/analyze.py              # all figures + results/summary.csv, results/film_fits.csv
python scripts/ceramic_arrhenius.py
pytest -q
```

Raw spectra: `data/raw/<sensor>__<label>.csv` (freq_Hz, Zre_Ohm, Zim_Ohm; Zim with its sign, i.e. negative for capacitive).
`scripts/extract.py` shows how they were taken from the original lab spreadsheets.

## References
* M. Schönleber, D. Klotz, E. Ivers-Tiffée, *Electrochim. Acta* 131 (2014) 20 — linear KK test.
* T. H. Wan, M. Saccoccio, C. Chen, F. Ciucci, *Electrochim. Acta* 184 (2015) 483 — DRT with RBF discretisation.
* Ya. S. Krashuk, L. R. Gabdulkhakova, O. I. Solovyev, abstracts of the MIPT scientific conference, 2025 (in Russian) — humidity and the true conductivity of Ag₃Sc₂(VO₄)₃.
* M. Saccoccio, T. H. Wan, C. Chen, F. Ciucci, *Electrochim. Acta* 147 (2014) 470 — re/im cross-validation for λ.
