# Using and modifying Kiste

The [main README](README.md) is the quick start. This guide follows one calculation from input files through to the chamber scores. All shell examples start in the Kiste directory. Use Python 3.10+ with [the required packages](requirements.txt) installed. On this workstation the interpreter used by Make is `~/.venvs/science/bin/python`. Run `source ~/.venvs/science/bin/activate` before using the `python3` commands directly. With a local installation, use `source .venv/bin/activate`.

**Choose the Case II calculation first.** [LIM2-UCC](models/lim2-ucc.nml) is the default `lim2`. [LIM2-RCC](models/lim2-rcc.nml) is the earlier alternative. The two files pair the shift and equilibrium curves at every temperature. `lim2_ucc` and `lim2_rcc` work as compatibility names. In the archived tables, `lim2` means UCC and `lim2_rcc` means RCC. Revision `009c04c` used `lim2` for RCC and `lim2_ucc` for UCC.

**Which Case I values are active?** Both current LIM2 files use the February seven-path Eckart result and the provisional reported equilibrium. [The source check](docs/case_i.md) covers the evidence and temperature assumptions. To repeat the earlier inputs from revision `fef6d2e`, run `python3 -m tools.case_i --export results/work/case_i`. Inspect `lim2-ucc_previous.nml` or `lim2-rcc_previous.nml` there. Each file is a complete scenario.

## 1. Find the input that controls your question

For interpretation of the results, open the [scientific report](report/kiste.pdf). The [LaTeX ZIP](report/kiste-latex.zip) includes the complete source and every required figure. The [report guide](report/README.md) lists the pages, data sources and commands to repeat the additional runs.

| To change… | Start here | Rebuild? |
|:--|:--|:--|
| The entire mechanism | `--models mcm lim1 lim2` or `make run MODEL=lim2` | No |
| C1 or C4 rates, capture, branching, formation yields, loss rates | [models/lim2.nml](models/lim2.nml) | No |
| Instrument data, timing, dilution, light, wall assumptions, fixed gases | [config/novelli.yaml](config/novelli.yaml) or [config/example.yaml](config/example.yaml) | No |
| Additional concentration time series | `species` in the YAML or `--species` on the command line | No |
| The set of one-at-a-time trials | [src/sensitivity.f90](src/sensitivity.f90) | `make` |
| A rate expression, measured signal or diagnostic | [src/chemistry.f90](src/chemistry.f90), [src/diagnostics.f90](src/diagnostics.f90) | `make` |
| The reaction network or new chemical species | [model/kiste.eqn](model/kiste.eqn), [tools/prepare_mechanism.py](tools/prepare_mechanism.py) | `make` with KPP available |
| Figures or narrative reports | [plotting/chamber.py](plotting/chamber.py), [kiste_report.py](kiste_report.py), [study_report.py](study_report.py) | Replot existing runs |

The **model file** selects the chemistry. The **experiment file** sets the shared chamber conditions. Comparison runs read the same forcing and doses for every selected mechanism. All numerical integration and perturbation trials are in Fortran. Python reads the EDF and YAML, starts an independent solver process per model, calculates errors and plots the results.

## 2. Verify the installation with a self-contained experiment

```sh
make -j4
make -j4 test
make list
make rates MODEL=lim2-ucc
make rates MODEL=lim2-rcc
make species
python3 kiste.py --config config/example.yaml --models mcm m2 lim1 lim2 \
  --jobs 2 --out results/tutorial
```

Open `results/tutorial/report.html` locally. It embeds the plots, so it works offline. A simple test is to inspect `results/tutorial/injections.csv`. The 4 ppbv C₅H₈ feed starts at 60 s and lasts 120 s. A second 3 ppbv feed starts at 1200 s and lasts 180 s. At 1245 s a 0.5 ppbv NO pulse overlaps that feed. NO then evolves chemically. There are no observation scores for this synthetic box.

`make rates` prints two rows per temperature. Check `k16_s`, `Keq_Z_beta`, the four yield columns and the partial capture coefficients. At 298 K the LIM2-UCC shift rates are 1.198045 and 9.37 s⁻¹. The Z/β ratios are 0.005 and 0.00972. LIM2-RCC keeps the same Case I inputs and uses 6.12 s⁻¹ and 0.00985 in Case II. A rate-table calculation needs no EDF and is a quick check before a long experiment.

## 3. Run the Novelli comparisons

The [SAPHIR guide](docs/chamber.md) explains the EDF fields, the log entries and the assumptions that fill gaps in the observations. These commands create different folders so that earlier runs remain available.

```sh
make lim2-compare OUT=results/work JOBS=3
make leuven OUT=results/work JOBS=3
python3 kiste.py --models mcm novelli_mcm m0 m1 m2 m3 lim1 lim2 \
  --out results/work/paper --jobs 3
python3 kiste.py --models lim1 lim2 --study lim1 lim2 \
  --out results/work/two_studies --jobs 2
python3 kiste.py --config config/novelli_18.yaml --out results/work/day18 --jobs 3
python3 kiste.py --config config/novelli_19.yaml --out results/work/day19 --jobs 3
```

* `--models` defines the baseline curves and their order. A `--study` list selects the mechanisms for additional integrations. Any studied mechanism missing from the list of curves is added automatically. With no `--models` the run uses the list in the YAML.
* `--jobs` sets the maximum number of simultaneous solver processes. A single model's sensitivity trials run sequentially inside that process. `make -j4` controls compilation.
* `--no-plots` writes numerical output and text reports without spending time on plots. To draw them later run `python3 kiste.py --replot results/work/paper`. The saved inputs and trajectories suffice.
* The default experiment uses 20 July. To point it to an external copy, add `--edf /absolute/path/to/2016-07-20.Isoprene_OH_Oxidation.SAPHIR.edf`. For 18 or 19 July choose the matching YAML before changing the path. Copying a YAML to a different directory changes how its relative EDF glob resolves.

For the full set of reports with the same layout as the delivered results, run `make campaign OUT=results/repeat JOBS=3`. It uses the standard configurations and requires all three days. If only 20 July is available, use `make study OUT=results/repeat JOBS=3` and `make reports OUT=results/repeat`. The latter includes the available comparison runs. The full campaign also includes `make forcing` for seven additional low-NO chamber trials and `make convergence` for numerical checks. The campaign looks for the earlier Tier-2 project at `../../../Isoprene-RenormGroup/codes/Tier-2_updated/Isoprene_Tier-2_Python`. Set `TIER2=/absolute/path/to/that/folder` for another location. A saved Python reference can be reused when the original folder is absent.

### Separate the causes of the model differences

For the Case I change, `make case-i-compare OUT=results/work JOBS=2` runs the four schedules, checks the M3 comparison, and writes `results/work/effects/case_i.csv`. It tests the old inputs, each new parameter alone, the full pair, the two spreadsheet K values and a temperature-independent K. The [results by feed](results/effects/case_i_windows.csv), [product means](results/effects/case_i_products.csv) and [earlier isomer exposures](results/effects/previous_exposure.csv) help explain the changes. With the original local files, `make audit-case-i` reproduces the seven-path rate without running the chamber.

The [Case I guide](docs/case_i.md) explains the earlier rate and K, the new pair, and why restoring only one of them can give a misleading comparison. The following command generates all fourteen namelists without the private workbooks. Use the same names with `lim2-rcc` for the RCC controls. Add `--doses logged` for nominal amounts.

```sh
python3 -m tools.case_i --export results/work/case_i
python3 kiste.py --models m3 results/work/case_i/lim2-ucc_previous.nml \
  results/work/case_i/lim2-ucc_rate_only.nml \
  results/work/case_i/lim2-ucc_equilibrium_only.nml lim2-ucc \
  --out results/work/case_i_steps --jobs 2
```

The [Case I time series](results/reports/case_i_chamber.pdf) show both LIM2 variants. The [direct distances](results/effects/case_i_m3.csv) compare trajectories at valid instrument times, with the sum of absolute M3 concentrations as denominator. The [interval scores](results/effects/case_i_windows.csv) also show how the agreement changes after each addition. Use `python3 -m tools.case_i --out results --check` to verify these three Case I summaries without the original chamber measurements.

For an isolated test of the Case II kinetics, run `python3 kiste.py --models m3 m3_case2_ucc m3_case2_rcc lim2-ucc lim2-rcc --out results/work/m3`. Both [UCC](models/m3_case2_ucc.nml) and [RCC](models/m3_case2_rcc.nml) controls keep the Case I mechanism and the 75% HPALD fraction of M3. `make m3-compare OUT=results/work JOBS=2` also tests the nominal schedules. See the [two-page comparison](results/reports/m3_diagnostics.pdf) and [window scores](results/effects/m3_windows.csv).

The full [factor analysis](docs/lim2_effects.md) compares both LIM2 variants to eight reference mechanisms. For the archived numbers, use `make check-effects`. No chamber files are needed for that check. For a new calculation with the original measurements use the **same output root** for all steps.

```sh
make campaign OUT=results/repeat JOBS=3
make paper-runs OUT=results/repeat JOBS=3
make effects OUT=results/repeat JOBS=4
make check-effects OUT=results/repeat
```

The third step integrates more than two thousand model and dose combinations. Matching calculations are reused from `build/effects/`. Each record is keyed to the solver, code, namelist, chamber forcing, event and measurement inputs. A repeated command completes any missing cases. The new CSVs and `models.zip` are written under `results/repeat/effects/`. The solver uses ordinary Fortran namelists throughout. For a quick comparison of two or three changed rates, copy a model as in Section 4 and run it directly.

To select an input visually, download [the offline comparison](report/lim2-explorer.html), open it in your browser and choose the chemistry and signal. The **Save model** link gives the exact `.nml` for the displayed selection. The two dose choices change the experiment separately. Pass `--doses logged` for the nominal amounts or `--doses koh` for inferred amounts. The explorer uses archived results and requires no network connection. Section 03 lists seven Case I settings with their effects. Choose a measured signal to compare each injection interval against SAPHIR and M3. Select a Case I row to load its model into section 02 for export.

To reproduce one hybrid from the index, open [models.csv](results/effects/models.csv), find the target, reference and active switches, and extract the matching `.nml` from the [model archive](results/effects/models.zip). For example, the following commands re-run the Case II shift change alone on the M3 reference with explicit capture.

```sh
python3 -m zipfile -e results/effects/models.zip results/work/hybrids
index=results/work/hybrids/models.csv
base=$(awk -F, '$1=="lim2-ucc" && $2=="m3" && $3=="reference_capture" {print $4}' "$index")
name=$(awk -F, '$1=="lim2-ucc" && $2=="m3" && $3=="shift_II" {print $4}' "$index")
python3 kiste.py --models m3 "results/work/hybrids/$base.nml" "results/work/hybrids/$name.nml" \
    lim2-ucc --out results/work/case_ii --jobs 3
```

Compare the middle two runs to isolate the change in the Case II rate. The original M3 curve uses direct products. The `reference_capture` input adds the capture intermediate at identical net yields. Comparing these first two curves quantifies the effect of this extra step.

## 4. Set one or both isomers independently

Keep the published input files intact and name the trial explicitly. Each input filename becomes a directory name and a plot label. Give the `name` inside the file a descriptive value for the solver log. Distinct filenames are required in one comparison.

```sh
cp models/lim2.nml models/trial.nml
```

Edit the copy, keeping the three sections and the closing `/` on its own line. The following **illustrative perturbation** sets Case I to 0.90 s⁻¹ at 298 K with 80% α capture and retains the standard LIM2 Case II. It is an example of a scenario, with no fit to the experiment.

```fortran
&mechanism
 name='Trial C1', pathway='resolved', exchange='mcm', hpcarp='novelli', photolysis='novelli'
/
&case_i
 shift='lim1', k16_298_s=0.90
 equilibrium='vanthoff', keq_298=0.005, dh_over_r_k=1653
 capture_cm3_s=2.4e-11, alpha=0.80
 hpald_from_alpha=1.0, hpald_from_gamma=0.0, hpce_from_gamma=0.0002
 hpald_j_scale=1.0, hpald_oh_scale=1.0, hpce_loss_s=0.0
/
&case_ii
 shift='ucc', k16_298_s=9.37, equilibrium='ucc'
 capture_cm3_s=1.3e-11, alpha=0.50
 hpald_from_alpha=1.0, hpald_from_gamma=0.0, hpce_from_gamma=0.025
 hpald_j_scale=1.0, hpald_oh_scale=1.0, hpce_loss_s=0.0
/
```

```sh
make rates MODEL=trial
python3 kiste.py --models mcm lim1 lim2 trial --study trial \
  --species OH HO2 C5H8 CISOPAO2 CISOPCO2 ZZOH1 ZZOH4 C5HPALD1 C5HPALD2 HPCE1 HPCE4 \
  --out results/work/changed_c1 --jobs 3
```

The Case I label denotes addition of OH to C1. Its first-generation Z-δ peroxy is `CISOPAO2`. Case II is 4-OH, with `CISOPCO2`. The shift produces `ZZOH1` or `ZZOH4`. The subsequent O₂ capture uses `capture_cm3_s`. In the trial, omitting `gamma` gives `gamma = 1 − alpha = 0.20` in Case I. A γ5 probability of 0.0002 within γ implies a net HPCE yield of 0.00004 per captured allyl, or 0.004%.

### Common edits

| Experiment | Exact change |
|:--|:--|
| Double one intrinsic 1,6-H rate at all T | Multiply that case's `k16_298_s` by 2 while retaining its `shift` and `equilibrium`. For a profile without an anchor, first read its value at 298 K |
| Change Z/β in either case | Use `equilibrium='vanthoff', keq_298=0.005, dh_over_r_k=1653`. Change the positive ratio and ΔH/R as needed. Set `dh_over_r_k=0` for a constant ratio. Remove both numeric fields when switching to a built-in equilibrium profile |
| Keep a 298 K rate constant across the run | Set `shift='constant'` and specify `k16_298_s`. A table-based equilibrium still has its own temperature limits |
| Compare the alternate Case II calculation | Use [lim2-rcc.nml](models/lim2-rcc.nml) for the paired RCCSD(T) calculation at 6.12 s⁻¹. The earlier [lim2_ucc.nml](models/lim2_ucc.nml) gives the same chemistry as the current [lim2.nml](models/lim2.nml) |
| Change the capture site | Supply `alpha` only or change `alpha` and `gamma` together so their sum remains one |
| Change the γ5 probability | Set `hpce_from_gamma` to the fraction of γ entering HPCE + OH. For the alternate 0.25% interpretation use `0.0025` |
| Change δ-HPALD selectivity at fixed capture | Set `hpald_from_alpha` and, if justified, `hpald_from_gamma`. The remaining α yield enters an unassigned tracer. Residual γ enters di-HPCARP |
| Specify direct effective rates | Replace `hpald_from_alpha` with `hpald_alpha_cm3_s` and/or `hpce_from_gamma` with `hpce_cm3_s`. For standard Case II those coefficients are `6.5e-12` and `1.625e-13` cm³ molecule⁻¹ s⁻¹ |
| Change photolysis or OH attack | Multiply one isomer's `hpald_j_scale` or `hpald_oh_scale`. Define both as 1 for the preset rates |
| Explore an additional irreversible HPCE loss | Set `hpce_loss_s` in s⁻¹. For a one-hour e-folding time use `2.7777778e-4`. The default is zero |

The [full model reference](models/README.md) explains the limits on partial rates. Fractions use the range 0–1. Use `pathway='resolved'` for explicit O₂ capture. In `branches` the labels α and γ refer to the direct HPALD and di-HPCARP partitions. The first-generation rate is intrinsic to the corresponding Z radical, while `kbulk_s` also depends on the fractions of all primary peroxy radicals.

## 5. Change the injections, illumination and physical constraints

Copy [config/example.yaml](config/example.yaml) for a prescribed box. An event contains a species, start and duration in seconds and a **total amount** in ppbv. This example initializes ozone through the constant block already in the file, feeds isoprene at 0.020 ppbv s⁻¹ for 200 s and adds a pulse of NO during the feed.

```yaml
events:
  - {species: C5H8, start_s: 300, duration_s: 200, amount_ppb: 4.0}
  - {species: "NO", start_s: 365, duration_s: 0, amount_ppb: 0.2}
```

Set `chamber.hold_no: false` in the YAML's `chamber` mapping for this pulse. Quote `"NO"` because YAML can read unquoted NO as a Boolean. `M_NO`, `M_NO2`, `M_O3` and `hono_cm3` supply initial values for free gases. When `hold_no`, `hold_no2`, `hold_o3` or `hold_hono` is true the corresponding species is imposed throughout the run. Injecting a held species would count the constraint twice and is rejected.

Feed segments may overlap. To approximate a measured feed profile, use several contiguous events with their own segment totals. The integrator stops at every boundary. A duration of zero adds the entire amount before recording that timestamp. A pulse at `start_s` can initialize other species. All times must lie within the experiment. Choose `output_step_s` to resolve short features. The environmental updates also obey `chamber.forcing_step_s`, and the stiff integrator adapts its own internal steps.

For SAPHIR the three 20 July delivery options test different input assumptions.

```sh
python3 kiste.py --models lim1 lim2 --doses koh --duration 120 --out results/work/inferred
python3 kiste.py --models lim1 lim2 --doses logged --duration 60 --out results/work/log_60
python3 kiste.py --models lim1 lim2 --doses tier2 --out results/work/pulses
```

`koh` infers the amounts from the OH-reactivity jumps, `logged` uses the stated `amount_ppb`, and `tier2` uses the inferred amounts at instantaneous anchor times. `--duration` changes all C₅H₈ feeds. For different durations edit the separate events. In `koh` mode editing `amount_ppb` alone leaves the inferred amount unchanged for an event with an `anchor_s`. Check the actual schedule in `injections.csv`.

### Vary a chamber source independently of chemistry

The effective HONO is a common assumption in the original comparison. The following trial multiplies its configured concentration by 1.5 in both mechanisms. It retains the inferred doses and leaves all other inputs fixed.

```sh
python3 kiste.py --models lim1 lim2 --hono-scale 1.5 --out results/work/hono_150
```

`--hono-scale` multiplies `chamber.hono_cm3`. For `hold_hono: true` the value stays fixed, and for `hold_hono: false` it applies only at initialization. The effective value is saved in `settings.yaml`. Specify a nonzero `hono_cm3` in the file to start from a nonzero reference. To compare all of the standard alternatives use `make forcing OUT=results/work`, then `make reports OUT=results/work` after the standard `make study OUT=results/work` in the same folder.

## 6. Select model species and interpret the plots

`make species` gives the accepted names, including the added epoxides and allyls. The default diagnostic channels are always present. `--species` replaces the extra list in the YAML. `--species all` exports all 616 selectable species and tracers. This creates large files. A compact list also makes the selected-species figures easier to read.

| Quantity | Field in `timeseries.csv` | Units or meaning |
|:--|:--|:--|
| Clock and analysis mask | `time_s`, `observed` | UTC seconds for SAPHIR or elapsed seconds for the example. 1 selects an analysis row |
| Additional MCM concentrations | `raw_C5H8`, `raw_OH`, etc. | molecules cm⁻³. Multiply by 10⁹ and divide by `air_cm3` for ppbv |
| LIF comparisons | `OH_cm3`, `HO2star_cm3`, `RO2star_cm3` | molecules cm⁻³, with interference corrections for the starred signals |
| True radical pools | `HO2_cm3`, `RO2_cm3` | Model concentrations before the LIF operator |
| GC comparison | `PRODUCT_ppb` | MVK + MACR + the five ISOPOOHs in ppbv |
| Products by family | `HPALD1_ppb`, `HPALD4_ppb`, `HPCE1_ppt`, `HPCE4_ppt` | HPALDs in ppbv, HPCEs in pptv. Case II HPALD is the York species `C5HPALD2` |
| Shift rate and equilibrium | `k16_C1_s`, `k16_C4_s`, `Keq_C1`, `Keq_C4` | Intrinsic rates in s⁻¹ and dimensionless Z/β ratios |
| Gross fluxes | `F16_C1`, `F_HPCE_C4`, etc. | molecules cm⁻³ s⁻¹ |
| Cumulative production | `cum_F16_C1_ppb`, `cum_F_HPCE_C4_ppb`, etc. | Equivalent ppbv produced up to that time. Subsequent loss leaves these integrals unchanged |

To extract a specific time series in Python, run this from Kiste after `make study` or use the supplied results.

```python
import pandas as pd

f = pd.read_csv("results/study/lim2/timeseries.csv")
w = f.loc[f["observed"] == 1].copy()
w["hour_utc"] = w["time_s"] / 3600
w["C1_Z_ppt"] = 1e12 * w["raw_CISOPAO2"] / w["air_cm3"]
print(w[["hour_utc", "OH_cm3", "C1_Z_ppt", "HPCE1_ppt", "HPCE4_ppt"]].head())
```

## 7. Find the underlying numerical result

The [plot gallery](docs/plots.md) links to the archived figures. After a local run, open a directory such as `results/study/`. The generated `report.html` includes a narrative, tables and plots. The Markdown version `report.md` links to vector figures. Raw model files are one directory deeper, for example `results/study/lim2/`.

| File in the run | Contents |
|:--|:--|
| `settings.yaml`, `manifest.json` | Effective configuration, hashes of input EDF, solver and model files, studied models and list of files produced |
| `forcing.csv`, `injections.csv`, `observations.csv` | Forcing rows, implemented injections and original measurements if present |
| `scores.csv`, `injection_scores.csv` | One row per paired signal, overall and by injection interval. Ratios compare means, NMAE measures pointwise error |
| `summary.csv` | Model means and peaks using every analysis row, even when individual instruments have gaps |
| `formation.csv` | Gross formation integrated between isoprene starts and through the last analysis time |
| `sensitivity_scores.csv` | Errors for each trial at the valid instrument times with differences from its own baseline |
| `figures.pdf`, `plots/` | Combined plots plus separate PNG and PDF versions |
| `lim2/model.nml`, `lim2/experiment.nml`, `lim2/events.dat`, `lim2/forcing.dat` | Four inputs that reproduce a standalone Fortran run |
| `lim2/solver.log`, `lim2/reference_rates.csv` | Accepted steps, RO₂ drift, minimum concentrations and reference coefficients |
| `lim2/timeseries.csv` | Full model trajectory with the diagnostics and requested raw species |
| `lim2/sensitivity.csv`, `lim2/sensitivity_timeseries.csv` | Mean responses and selected time traces for the one-at-a-time trials |

The [sensitivity guide](docs/sensitivity.md) explains how to distinguish a change in the model's mean from a change in error against the measurements. The two values can have opposite signs. The score for OH uses the 314 valid OH samples on 20 July. The sensitivity mean uses all 385 analysis rows.

## 8. Replay a run using Fortran alone

The executable takes a model namelist and an experiment namelist. The latter looks for two data files in the process working directory. Work in a fresh directory to protect the archived results.

```sh
mkdir -p results/replay_m2
cp results/study/m2/model.nml results/study/m2/experiment.nml \
   results/study/m2/events.dat results/study/m2/forcing.dat results/replay_m2/
(cd results/replay_m2 && ../../build/kiste model.nml experiment.nml)
cmp results/replay_m2/timeseries.csv results/study/m2/timeseries.csv
```

For LIM1 or LIM2 the study's saved `experiment.nml` has `sensitivities=.true.`. Set it to `.false.` in your copy to run only the baseline. For time-dependent inputs of your own, the [forcing and event formats](docs/chamber.md#standalone-fortran-input) are plain text. Python handles the measurement comparison and figures separately.

## 9. Change the source and verify it

* The original [York export](model/mcm_latest_export.eqn) is protected by a checksum and stable reaction indices. Add new paths in [kiste.eqn](model/kiste.eqn) and assign their coefficients in `apply_rates` in [chemistry.f90](src/chemistry.f90). An inactive pathway needs a zero coefficient in the other scenarios. Include a produced peroxy radical in the RO₂ accounting if appropriate. Review the reaction counts, grouping and checks in [prepare_mechanism.py](tools/prepare_mechanism.py).
* [experiment.f90](src/experiment.f90) reads forcing and sets the rates and sources. [chamber_physics.f90](src/chamber_physics.f90) supplies the derivative and sparse-Jacobian corrections. [simulation.f90](src/simulation.f90) advances the chemistry between events. [peroxy_balance.f90](src/peroxy_balance.f90) provides the independent steady-state diagnostic.
* To add an output, update [diagnostics.f90](src/diagnostics.f90). Use `trace_ids` for extra sensitivity time traces. For a new observed quantity update `COMPARISONS` in [kiste_io.py](kiste_io.py), the plot definitions and the reporting labels. The generated `build/gen/rate_groups.csv` identifies the reactions scaled together.
* [generate.py](tools/generate.py) prepares the kernel in `build/gen/`. Files there are regenerated. Edit the sources above. A changed reaction graph requires KPP even with the portable package.
* Run `make -j4 test` and `make -j4 debug`. For the standard numerical check run `make convergence OUT=results/work`. This changes forcing intervals and solver tolerances independently. Always compare the MCM control before interpreting a changed pathway.

For the separate steady-state benchmark, run `make bulk-check OUT=results/work`. This builds `build/bulk_scan`, which calculates rates for a common prescribed peroxy sink. Use `build/bulk_scan models/lim1.nml models/lim2.nml` for the two Leuven files alone. The chamber ODE uses each actual sink. See [the benchmark equations](docs/chemistry.md#independent-stationary-benchmark).

The complete standard suite ends with `make verify-campaign`. This can also run separately on the saved results. It checks all 97 baseline trajectories including repeated controls, all 115 perturbation trajectories, comparisons at the original sample times and the cumulative product balances. The check assumes the shipped experimental design. For your own design, use the per-run output, `manifest.json` and the test suite.

## 10. Troubleshooting

| Symptom | Check |
|:--|:--|
| Missing Python module | Use the same interpreter for pip and Make, e.g. `make PYTHON=.venv/bin/python` |
| Missing `bin/kpp` or KPP inputs | Point `KPP_HOME` to the installation root or use the [portable source archive](README.md#installation-on-another-machine) for the unchanged graph |
| Zero or multiple EDF matches | Select one file with `--edf` and check the YAML's relative path and date |
| Invalid species `False` | Quote `"NO"` in YAML lists and events |
| Cannot inject a constrained species | Disable its `hold_*` option or use the measured constraint itself |
| Require α + γ = 1 | Remove one of the two entries or edit both. Provide fractions, and check the separate γ product budget |
| Case II requires 280 to 320 K | Check the temperature units and the actual range. Both the RCC/UCC shift and equilibrium tables have this limit |
| Missing or unexpected figures | Check `manifest.json` for the latest run. A reused directory may contain older user files. Use a fresh `--out` when changing run design |
| Cross-run report rejects mismatched models | The books compare the standard suite. Recompute the suite in a new directory or use the per-run report for custom files |
