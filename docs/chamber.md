# Chamber inputs and observations

## SAPHIR on 20 July 2016

[Novelli et al. (2020)](https://acp.copernicus.org/articles/20/3333/2020/) describe a three-injection experiment at low NO. Use [config/novelli.yaml](../config/novelli.yaml) for the corresponding `TYRE-HH66_8cff` data in `../Novelli_data`. The 20 July EDF and the Tier-2 copy have the same SHA-256 digest, `fe947d906ba755ad4c4fbe2ef2cfb14c7415e4811917319ca57bbcb4346197bb`.

The record contains 385 one-minute samples from 08:35:30 through 14:59:30 UTC. NO averages 0.12609 ppbv. The model uses the logged roof and injection times. The exact isoprene delivery profiles are unknown. The default 120 s rectangular feed approximates chamber mixing. Set `duration_s` to zero for a pulse. A pulse is included in the output at its start time. A finite source runs from its start up to, and excluding, its end.

| Event | Log start UTC | Start (s) | Nominal (ppbv) | Tier-2 anchor UTC | Inferred (ppbv) |
|---|---|---:|---:|---|---:|
| 1 | 08:32:00 | 30720 | 4.3 | 08:35:30 | 4.824034 |
| 2 | 10:35:00 | 38100 | 4.0 | 10:35:30 | 5.191558 |
| 3 | 12:36:50 | 45410 | 4.0 | 12:35:30 | 5.535568 |

`doses: koh` uses the logged starts and the Tier-2 OH-reactivity estimates. `doses: logged` applies `amount_ppb` directly. `doses: tier2` uses the inferred values with zero duration at the anchors. Anchors are estimators inherited from the earlier model. The third anchor precedes the logged start by 80 seconds. Removing `anchor_s` from an event always selects its literal amount and timing.

For the first inferred dose, subtract 1 s⁻¹ of background reactivity from the first observed kOH. For later doses subtract the median kOH from −12 to −3 minutes from the maximum between +3 and +12 minutes around the anchor. Convert with `Δppbv = 10⁹ ΔkOH / (M kOH+isoprene)`, `kOH+isoprene = 2.70e−11 exp(390/T)` in cm³ molecule⁻¹ s⁻¹ and `M = 10⁻⁴ P_hPa / (kB T)` in molecule cm⁻³. The same doses apply to all mechanisms. Because the default uses measured kOH, a small kOH bias alone does not validate the chemistry.

## Measured and assumed conditions

* `T` is interpreted as K despite the EDF temperature label. The observed range is 308.59–318.52 K. Pressure is in hPa, H₂O in mole percent, dilution in s⁻¹, solar zenith angle in degrees and NO, NO₂ and O₃ in ppbv. The per-interval N₂ and O₂ concentrations are 0.78 M and 0.21 M, matching the original MCM driver.
* NO, NO₂ and O₃ are constrained. T, P, water, dilution and light are time dependent. At a forcing point the constrained concentrations are imposed directly. Within a step the forcing is evaluated at the midpoint from linearly interpolated measurements. The default update interval is at most 10 s. Changes in density rescale concentrations to preserve the mixing ratios of inert tracers.
* The EDF provides J(NO₂), J(O₃ → O¹D), J(H₂O₂), the HCHO radical and molecular branches, J(CH₃CHO), J(MACR), J(MVK) and three glyoxal channels. The two MACR channels and the two MVK channels divide their respective measured totals equally. The other clear-sky rates, including J(HONO), scale with measured J(NO₂) divided by the clear-sky value. A closed roof or zenith angle of at least 90° sets all photolysis frequencies to zero.
* The EDF begins after the first injection. Outside the data window the model holds boundary meteorology and sunlit light levels. The ozone constraint ramps to the first measured value over the logged 25 s addition beginning at 07:10. NO and NO₂ ramp from zero at the 07:16 roof opening to their first measurements. The roof closes at 15:00. Post-closure gas constraints use the last measurement. These intervals give an approximate spin-up and context for the 24 h figure. They are excluded from scores.
* The original zero-air HONO and HCHO source fits are missing. The standard configuration holds the previous Tier-2 effective HONO at 3.1394411623 × 10⁹ molecule cm⁻³. Tier-2 obtained that value from early OH through 10:30 UTC. No mechanism gets its own fit. The HCHO wall rate is 0.30 ppbv h⁻¹ times `JNO₂ / 0.005 s⁻¹`. The sensitivity table includes 0, 0.30, 0.60, 1.20 and 1.80 ppbv h⁻¹.
* The imposed 1 s⁻¹ background OH sink forms HO₂. All freely evolving species experience measured dilution. Other than constraints and explicit initial doses, initial concentrations are zero. CO is interpreted as a change in ppbv, consistent with the earlier analysis and magnitude of the data. Negative instrument noise remains in the comparison.

## Observation operators

| Model column | EDF column | Samples | Comparison |
|---|---|---:|---|
| `OH_cm3` | `OH_LIF` | 314 | OH number density |
| `HO2star_cm3` | `HO2_LIF` | 209 | HO₂ plus the modelled interference I |
| `RO2star_cm3` | `RO2_LIF` | 158 | OH + HO₂ + total RO₂ − HO₂* |
| `kOH_s` | `M_KOH` | 146 | Gross OH reactivity, including the background and excluding the five ISOPOOH species |
| `ISOP_ppb` | `M_C5H8_GCFID` | 12 | Isoprene |
| `PRODUCT_ppb` | `M_MVK_MACR_GCFID` | 12 | MVK + MACR + all five ISOPOOH species with unit relative sensitivity |
| `CO_delta_ppb` | `M_CO_PIC` | 385 | Change in CO |

I is 30% of the two E/β/Z families plus ISOP34O2, with a further 10% of HMVKAO2, HMVKBO2, MACO3, MACRO2 and MACROHO2. All raw species outputs are molecule cm⁻³. Fluxes `F_*`, `F16_*` and `OH_primary` are molecule cm⁻³ s⁻¹. `OH_regeneration` is `1 − OH_primary / (kOH [OH])` following the paper's Eq. 2, using the constrained HONO surrogate. Empty denominators give zero as a placeholder.

Scores use only finite instrument values at the original times. The ratio is mean model divided by mean measurement. Bias, mean absolute error, root mean squared error, Pearson correlation, normalized mean bias and absolute error are in `scores.csv`. Normalized MAE divides by the mean absolute observation. Sensitivity responses use the complete set of 385 times for every output, so the baseline means in these two tables can differ. The additional `sensitivity_scores.csv` samples each trial at the valid instrument times. See [the sensitivity guide](sensitivity.md) for formulas and an example.

The `cum_F*` columns are cumulative 1,6-H shifts and gross formation of HPALD, di-HPCARP, HPCE and unassigned products in equivalent ppbv for each family. They advance on internal solver steps, scale with air density and retain the history when a molecule is consumed or diluted. `formation.csv` differences these integrals at the starts of successive isoprene injections and the last analysis time. `injection_scores.csv` uses each instrument sample exactly once within those windows.

## Checks on 18 and 19 July

The companion runs test transfer to other SAPHIR conditions with the same effective HONO, 1 s⁻¹ background OH loss and light-scaled HCHO source. All three of the following comparisons use nominal 120 s rectangular feeds. Each day supplies its own EDF meteorology, light, gases and dilution. The [main 20 July experiment](../config/novelli.yaml) separately infers the dose from kOH.

| Day in 2016 | Config | EDF rows and interval UTC | Mean NO, pptv | Injection starts UTC | Nominal ppbv |
|---|---|---|---:|---|---|
| 18 July | [novelli_18.yaml](../config/novelli_18.yaml) | 320, 10:00:30–15:19:30 | 291 | 10:00, 12:00:20, 13:54:20 | 5 / 4 / 4 |
| 19 July | [novelli_19.yaml](../config/novelli_19.yaml) | 360, 08:45:30–14:44:30 | 447 | 08:32, 10:43, 13:22 | 4.5 / 4 / 4 |
| 20 July | [novelli.yaml](../config/novelli.yaml) with `--doses logged` | 385, 08:35:30–14:59:30 | 126 | 08:32, 10:35, 12:36:50 | 4.3 / 4 / 4 |

For the supplementary days the nearest measured values are extended outside the observation window. The 20 July O₃ and NOₓ ramps are specific to its log. On 18 July roof closing starts at 15:16 in the log. The model turns off photolysis at 15:17:30 when `ROOF_ALL` reaches 0.5. The final three samples stay in the comparison. On 19 July the first addition begins 13.5 minutes before the first measurement. Measured NO already reflects the 10:20 NO addition, so no additional NO dose is applied. These different initial conditions limit between-day comparisons.

## YAML field reference

| Input | Meaning |
|---|---|
| `models` | Preset names or paths for a comparison. The command-line `--models` list takes precedence |
| `species` | Optional list of additional MCM species, or `[all]`. Quote `"NO"` in YAML |
| `start_s`, `end_s`, `output_step_s` | Start, end and reporting spacing in seconds. In the EDF window the input rows set the reporting times. Additional event boundaries are retained |
| `edf` or `constant` | Choose one. An EDF path or glob is relative to the config. A constant block supplies the fields listed below |
| `roof_open_s`, `roof_close_s` | Switch light on at opening and off at closure in EDF mode |
| `ozone_start_s`, `ozone_duration_s` | Optional pre-observation O₃ ramp. When present, it also enables the NO and NO₂ ramp from roof opening |
| `doses`, `events` | Delivery convention and list of additions. The default convention is `logged` |
| `chamber.hold_no`, `hold_no2`, `hold_o3`, `hold_hono` | Four Boolean constraints in the chamber mapping. Each defaults to true |
| `background_s`, `hono_cm3`, `hcho_ppb_h` | Background OH loss in s⁻¹, effective HONO in molecules cm⁻³ and HCHO source in ppbv h⁻¹ at J(NO₂) = 0.005 s⁻¹. Each defaults to zero |
| `forcing_step_s` | Maximum interval between midpoint forcing updates. Default 60 s, SAPHIR configurations 10 s |
| `method`, `rtol`, `atol` | Rosenbrock method (default 5), relative tolerance (10⁻⁵), absolute tolerance (0.01 molecules cm⁻³) |

The last four rows are entries under `chamber`. For constant conditions, use `SZA` to gate light and specify any measured photolysis frequencies in s⁻¹. The default initial state for all non-prescribed chemical species is zero.

## Other experiments

Copy [config/example.yaml](../config/example.yaml) for a standalone illuminated box with two isoprene feeds and a NO pulse during the second feed. A constant environment needs `T, P, H2O, DILUTION, M_NO, M_NO2, M_O3, SZA`. Photolysis fields are optional. A missing channel or a value of −1 requests its MCM rate with any specified NO₂ light scaling. Use a dark zenith angle for a chamber with light off. NO, NO₂, O₃ and HONO can each be initial values or fixed by switching their `hold_*` settings. Disable the corresponding hold before injecting one of those species. Quote `"NO"` in YAML to prevent boolean conversion.

An event supplies a species name, start time in seconds, duration in seconds and total amount in ppbv. Multiple additions to the same species are additive. The box splits each interval at every source boundary even when the output grid misses it. A zero-duration event at the initial time sets a starting amount. `species: [all]` exports all 616 species and accounting tracers. For a smaller list the plotting program also generates selected-species figures. Reservoirs such as water are prescribed by the environment.

## Standalone Fortran input

Every output directory for a model includes `model.nml`, `experiment.nml`, `events.dat` and `forcing.dat`. Copy those four files into a working directory, edit them and run the compiled binary there. The two data file paths in the experiment namelist are relative to the process working directory. `sensitivities=.true.` enables the additional experiments.

`events.dat` starts with the number of additions. Each subsequent row is `species start_s duration_s total_ppbv`. `forcing.dat` starts with the row count and has this whitespace-separated order, one row per time.

```text
time_s T P H2O DILUTION M_NO M_NO2 M_O3 SZA JNO2 JO1D JH2O2 JHCHOR JHCHOM JCH3CHO JMACR JMVK JGLY_H2 JGLY_HCHO JGLY_HO2 illuminated observed
```

`illuminated` gates light on the interval starting at the row. `observed` selects the analysis rows for the sensitivity means. Both flags use 0 or 1. Custom time-varying experiments can use this interface without an EDF. Times must increase and all doses must lie inside the scheduled interval. The executable writes `timeseries.csv`, `reference_rates.csv` and optionally `sensitivity.csv` and `sensitivity_timeseries.csv` in its working directory.
