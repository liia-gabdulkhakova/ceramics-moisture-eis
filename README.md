# Ceramic CO₂-sensor pellets become conducting between sessions in CO₂ and recover on drying

*An EIS + DRT study of four ceramic pellets through CO₂ pressure steps measured in four sessions days apart: Kramers–Kronig validation, distribution of relaxation times, equivalent-circuit fits.*

**Author:** Liia Gabdulkhakova · ORCID [0009-0004-3281-9018](https://orcid.org/0009-0004-3281-9018)

**Who did what.** Measurements: Liia Gabdulkhakova, in the group of O. I. Solovyov (MIPT), together with Ya. S. Krashchuk.
Analysis and code in this repository: Liia Gabdulkhakova. The raw spectra are published with the permission of O. I. Solovyov.
This CO₂ pressure-cycling series is a separate experiment from our earlier work on the response of
Ag₃VO₄ ceramics to carbon monoxide (CO).
The analysis was developed locally and uploaded to GitHub in December 2026.

Four ceramic pellets (CO₂-sensor prototypes `Local_02` … `Local_05` from the solid-electrolyte series in our sample log)
were kept in a holder inside a closed plastic container and measured at room temperature as part of the lab's study of how
moisture affects these ceramics. They went through the same sequence of gas steps, with one or two spectra (2 MHz → 2 Hz,
100 points) at every step. The steps were not done in one sitting: the source files are stored in folders named by date,
so the sequence took four measurement sessions over about three weeks.

| step | condition | session (folder date) |
|---|---|---|
| 0 | ambient air, 1 atm | 1 (30.04) |
| 1 | + 3 atm CO₂ → 4 atm total, 75 % CO₂ | 1 (30.04) |
| 2 | pressure released to 1 atm (75 % CO₂) | 2 (15.05), about two weeks later |
| 3 | + 3 atm CO₂ again → 4 atm, 94 % CO₂ | 2 (15.05), same day |
| 4 | released to 1 atm (94 % CO₂) | 3 (21.05) |
| 5 | ambient air over P₄O₁₀ (desiccant), repeated spectra while drying | 4 (from 22.05) |

65 spectra in total, one of which (`Local_02` drying `08_?`) is a duplicate of drying `08`. The protocol is decoded from the
header rows of the original lab spreadsheets (pressure and CO₂ fraction are written there for every spectrum; the CO₂
fractions are calculated from the pressures, not measured). Which composition each `Local_N` pellet has, and the
electrode geometry, were not recorded with the data (identifying them was left as a separate task in the lab), so the
analysis below relies only on what the spectra themselves show and gives resistances and capacitances, not conductivities.

The question: **what makes these pellets conducting at room temperature?**

## Main result

![protocol response](figures/fig1_protocol_response.png)

* **Adding 3 atm of CO₂ (1 → 4 atm total) changes almost nothing within the same session.** Step 0 → 1, |Z| at 1 kHz:
  −9 % for `Local_02`, +2 % for `Local_03`, −1 % and 0 % for `Local_04`/`Local_05`. In air `Local_04`/`Local_05` are nearly
  capacitive (phase −80…−84°, |Z|(1 kHz) ≈ 3.6–4.1 MΩ); their effective capacitance grows from 24 pF at 2 MHz to
  ≈ 39–43 pF at 1 kHz (dielectric loss), and below a few hundred hertz the signal reaches the analyser's reliable limit.
* **At the next session, about two weeks later, the pellets are conducting.** Step 1 → 2: |Z| at 1 kHz falls ×465
  (`Local_02`, 82 kΩ → 177 Ω), ×2.1 (`Local_03`) and ×364 / ×362 for `Local_04` / `Local_05`, which turn from almost pure
  capacitors into ~10 kΩ conductors. For `Local_04`/`Local_05` these factors are lower bounds, because their insulating
  state is close to the limit of the analyser and fixture.
* **After that the conducting state persists.** Step 2 → 3 (same day): −2…+41 %; step 3 → 4: +9 % (`Local_02`, which stays
  at ~180 Ω throughout) and −46…−93 % for the other three.
* **The high-frequency capacitance roughly doubles** between sessions 1 and 2: 22 → 39 pF (`Local_03`), 24 → 44 pF
  (`Local_05`). This is consistent with a thin high-permittivity layer forming on the pellets, but a change of holder or
  cables between sessions would give the same jump, so it is not taken as proof.
* **Drying over P₄O₁₀ restores the insulating state of `Local_02`** (177 Ω → 140–175 kΩ over 12 of the 13 drying spectra,
  even above the initial 90 kΩ in humid air), and |Z| at 10 Hz rises from 241 to 314–326 kΩ by the end of the series, with two small dips.
  Two drying spectra carry the experimenter's own note `mb_local_4` ("maybe Local 4") in their source file names
  (`Local_02` drying 03, `Local_05` drying 02), and both indeed match the `Local_04` drying spectra; they are left out.
  The `Local_04`/`Local_05` drying spectra (3.4–4.3 MΩ, 1–20 pF) look like an open circuit with stray capacitance and are
  not used as evidence of recovery.

**Conclusion:** the pellets became conducting between the first and second sessions and stayed conducting until they were
dried. Adding CO₂ itself changes nothing on the time scale of one session. Because each step is separated by days, this
protocol cannot tell whether the change was caused by the long exposure to CO₂ and room moisture, by the pressure
release, or by handling between sessions.

**Interpretation (a hypothesis, not proven by these data):** during the days in the container a conducting layer formed on
the pellet surface and in the grain boundaries: adsorbed and capillary-condensed water with CO₂ dissolved in it, and
possibly carbonate or hydroxocarbonate and ions leached from the ceramic. Such a layer conducts by proton hopping along
the water film, lowers the impedance and raises the permittivity, as reported for ceramics in humid air
(Farahani et al. 2014) and for room-temperature CO₂ sensing on oxides, where CO₂ dissolved in a water film forms
hydroxocarbonates (Tanvir et al. 2016); NASICON-type electrolytes also exchange Na⁺ for protons in contact with aqueous
solutions (Dück et al. 2025). The layer explains why the conducting state
lasts for days and survives re-pressurisation (`Local_02` stays at ~180 Ω), and why only drying removes it. A short-lived
effect of the release itself, such as fog from adiabatic cooling, would disappear within minutes once the gas warms
up again, so it cannot explain a state that persists from one session to the next.

This fits what we saw earlier on Ag₃Sc₂(VO₄)₃ ceramic: after years of drying, the low-frequency (grain-boundary) arc changed
by orders of magnitude with humidity while the bulk arc changed less than two-fold, and the pellet had still not reached
equilibrium with room air after two days (Krashchuk, Gabdulkhakova, Solovyov, MIPT conference abstracts, 2025).

**Proposed control experiment:** keep the same pellets for the same time in dry CO₂, in humid N₂ and in humid air, with the
same holder and cables throughout, log temperature and humidity, and record |Z|(1 kHz) daily and during each pressure change.

## Method

All code is in `eis/` (≈550 lines, numpy + scipy only) and was checked on synthetic spectra before touching real data
(`scripts/validate_synthetic.py`, `tests/`).

| step | what | why |
|---|---|---|
| Lin-KK test | linear Kramers–Kronig fit with a series capacitance, 4 RC elements per decade (Schönleber et al., 2014, 2015); the widest contiguous frequency window with rms residual < 2 % of \|Z\| is kept | finds where the data are causal and stable; insulating states reach the analyser's limit at low f, and a few points at the top of the range carry cable artefacts |
| model-free descriptors | \|Z\| at 1 MHz / 1 kHz / 10 Hz (inside the valid window only), C at 2 MHz | comparable for all states, no model assumptions |
| DRT | Tikhonov regularisation with Gaussian basis + NNLS, λ = 10⁻²; only peaks that survive a 100× change of λ (10⁻³…10⁻¹) are reported | separates processes by time constant without choosing a circuit |
| CNLS fit | `R0 – (R_film ‖ Q_film) – Q_lf`, modulus weighting, multistart, Jacobian errors | quantifies the film in the conducting states |

**Validation on synthetic data** (`figures/validation_synthetic.png`, `results/validation_synthetic.json`):
two RC arcs with 1 % noise → the arc resistances and capacitances are recovered within 0.5 % (the small series resistance R0
within 3–5 %); DRT peaks at the true τ (2.05 µs vs 2 µs, 10.7 ms vs 10 ms) with areas within 3.5 % (10 % for two strongly
overlapping CPE arcs). The Lin-KK residual is 0.9 % (= the noise) and rises only to 1.4 % when a slow drift is added, so the
test flags strong drift but is weakly sensitive to mild drift.
Side result: the usual µ-criterion for choosing the number of KK elements stopped too early
(9 elements, 3–5 % residuals on 1 %-noise data), so a fixed density of 4 per decade is used instead.
Also, without the series-capacitance term, the Lin-KK test rejects valid, nearly capacitive spectra
(the insulating pellets in air) over most of their range.

**Choosing λ for the DRT** (`scripts/lambda_selection.py`, `results/lambda_selection.json`). Both automatic rules I implemented
work on synthetic data but fail on these measurements: on the 63 spectra with at least 40 valid points, real/imaginary
cross-validation (Saccoccio et al., 2014) ends at the edge of its search grid for 42, and generalised cross-validation picks
λ < 10⁻⁴ for 47 (median 10⁻⁶), which produces spurious peaks. The reason is that real errors are not white noise (drift,
the capacitive tail at low f). So λ is fixed at 10⁻², and a peak is reported only if it stays within 0.3 decade when λ
changes 100-fold. Peaks within half a decade of the lowest frequency are discarded as window-edge artefacts.

![bode](figures/fig2_bode_all.png)

**DRT** of the conducting states shows one robust high-frequency process (film: 2.5–3.4×10⁵ Hz for `Local_05` in steps 2–3, 6.9×10⁵ Hz after the second release) and a
large low-frequency contribution at the edge of the window (electrode polarisation). The fitted low-frequency CPE exponent is
n ≈ 0.31–0.56 (table below). Part of this range is close to the 0.5 of semi-infinite diffusion, but a rough or porous electrode gives the same exponent,
so it is not taken as evidence of diffusion.

![drt](figures/fig3_drt.png)

| pellet | state | R_film, kΩ | n_film | n_lf |
|---|---|---|---|---|
| Local_04 | released, 75 % CO₂ | 3.4 ± 0.1 / 3.3 ± 0.1 | 0.70 / 0.72 | 0.53 / 0.52 |
| Local_04 | 4 atm, 94 % CO₂ | 5.6 ± 0.2 / 6.3 ± 0.2 | 0.70 / 0.67 | 0.49 / 0.56 |
| Local_05 | released, 75 % CO₂ | 9.66 ± 0.06 / 9.61 ± 0.06 | 0.82 | 0.44 |
| Local_05 | 4 atm, 94 % CO₂ | 10.3 ± 0.1 / 10.0 ± 0.1 | 0.82 / 0.83 | 0.36 / 0.33 |

The simple model leaves systematic residuals: ±4 % for `Local_05` (`figures/fig4_fit_example.png`), ~8 % rms for `Local_04`, so the `Local_04` values are indicative; a second film arc lowers χ² five-fold
but its parameters become uncertain (±20–30 %), so the simple model is reported.

## Limitations

* Moisture and CO₂ are not fully separated by this protocol (see above); the moisture mechanism is a hypothesis; there was no temperature or humidity logging.
* Pellet composition and electrode geometry are unknown, so only resistances and capacitances, not conductivities, are given.
* In air, `Local_04`/`Local_05` are valid only above a few hundred hertz (analyser limit); below that their |Z| is not reported.
* `Local_03` drifts: two spectra in the same CO₂ step differ by 60 % at 1 kHz, and one released-state spectrum is valid only above 1.6 kHz.
* Each step has one or two spectra, so there are no error bars between repeats beyond that.

## Appendix: activation energy of a ceramic pellet

From the Arrhenius table in the lab sample log (two arcs, 20–300 °C, l/S = 0.428 cm⁻¹; resistances read from Nyquist plots
to 2 significant figures; the composition of this pellet is not recorded on that sheet). Fit above 150 °C (4 points, so only
2 degrees of freedom; 95 % intervals include a ±5 % reading error):
bulk arc **0.32 ± 0.06 eV**, grain-boundary arc **0.50 ± 0.18 eV**, total **0.41 ± 0.10 eV**.
Below 150 °C the slope flattens, probably because of adsorbed water, the same theme as above.
In the log, R1 + R2 differs from the total resistance by 7 % at 100 °C and 19 % at 300 °C (reading errors of the arcs).
(The grain-boundary "conductivity" uses the pellet geometry, so it is an apparent value, not a specific one.)

![arrhenius](figures/fig6_ceramic_arrhenius.png)

## Reproduce

```bash
pip install -r requirements.txt
python scripts/validate_synthetic.py   # checks on synthetic spectra
python scripts/analyze.py              # all figures + results/summary.csv, results/film_fits.csv (~2 min)
python scripts/lambda_selection.py     # why lambda is fixed
python scripts/ceramic_arrhenius.py
pytest -q
```

Raw spectra: `data/raw/<pellet>__<label>.csv` (freq_Hz, Zre_Ohm, Zim_Ohm; Zim with its sign, i.e. negative for capacitive).
`scripts/extract.py` documents how they were taken from the original lab spreadsheets (not included in the repository).

## How to cite

Gabdulkhakova L. *Ceramic CO₂-sensor pellets become conducting between sessions in CO₂ and recover on drying* (2026).
GitHub: https://github.com/liia-gabdulkhakova/ceramics-moisture-eis (see `CITATION.cff`).

## References
* M. Schönleber, D. Klotz, E. Ivers-Tiffée, *Electrochim. Acta* 131 (2014) 20 — linear KK test.
* M. Schönleber, E. Ivers-Tiffée, *Electrochem. Commun.* 58 (2015) 15 — Lin-KK with a series capacitance.
* T. H. Wan, M. Saccoccio, C. Chen, F. Ciucci, *Electrochim. Acta* 184 (2015) 483 — DRT with RBF discretisation.
* M. Saccoccio, T. H. Wan, C. Chen, F. Ciucci, *Electrochim. Acta* 147 (2014) 470 — re/im cross-validation for λ.
* H. Farahani, R. Wagiran, M. N. Hamidon, *Sensors* 14 (2014) 7881, doi:10.3390/s140507881 — humidity sensors: protonic conduction in adsorbed water on ceramics.
* N. B. Tanvir, O. Yurchenko, Ch. Wilbertz, G. Urban, *J. Mater. Chem. A* 4 (2016) 5294, doi:10.1039/c5ta09089j — room-temperature CO₂ sensing on CuO via hydroxocarbonates, stronger in humid air.
* G. Dück et al., *J. Mater. Chem. A* 13 (2025) 3010, doi:10.1039/d4ta05638h — Na⁺/proton exchange of NASICON in aqueous solutions.
* Ya. S. Krashchuk, L. R. Gabdulkhakova, O. I. Solovyov, abstracts of the 67th MIPT scientific conference, 2025 (in Russian) — humidity and the true conductivity of Ag₃Sc₂(VO₄)₃.
