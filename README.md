# Kiste · isoprene chamber box model

Kiste simulates gas-phase isoprene oxidation in a well-mixed chamber. A Fortran solver integrates a detailed [MCM v3.3.1 isoprene mechanism](model/mcm_latest_export.eqn), timed injections, dilution and light-dependent chemistry. Python prepares inputs, compares predictions at instrument sampling times and makes plots and reports. The York export covers 1,944 reactions and 610 active species in the isoprene system. The model also tracks the additional Leuven pathways.

**LIM means Leuven Isoprene Mechanism.** One executable reads a separate model file for each scenario. Switch files or edit either isomer's parameters without recompiling. [The step-by-step guide](readm.md) shows how to make a run, change the kinetics, design an experiment and read the results.

## Results from the completed runs

**[Read the 35-page scientific report](report/kiste.pdf)** · [Editable LaTeX package](report/kiste-latex.zip) · [Main TeX file](report/kiste.tex) · [Page and build guide](report/README.md)

The report compares the mechanisms, follows each isomer through both generations and tests how the interpretation changes with the dose. It includes a new [primary peroxy loss budget](report/figures/overview.pdf) and [paired sensitivity tests with inferred and nominal amounts](report/figures/tradeoffs.pdf).

| Open | Contents |
|:--|:--|
| [Chamber report · PDF](results/reports/chamber.pdf) | Agreement with SAPHIR for 18–20 July 2016, the three injections, comparison to the reduced Python model, product formation and limitations |
| [Sensitivity report · PDF](results/reports/sensitivity.pdf) | LIM1 and LIM2, both cases, product responses, time traces and changes in measured errors |
| **[Plot gallery](docs/plots.md)** · [All 35 low-NO plots · PDF](results/study/figures.pdf) | Individual PNG and vector PDF figures, by experiment, mechanism and sensitivity test |
| [Chamber analysis](docs/low_no.md) · [Sensitivity analysis](docs/sensitivity.md) | Findings, assumptions, calculations and links to the underlying output |

In the main 20 July experiment, the ratio of predicted to measured mean OH was 0.597 for York MCM, 0.745 for LIM1 and 0.784 for LIM2. LIM2 reduced normalized mean absolute error relative to LIM1 for all seven signals, yet the radical means remained low. The inference depends on the injected amounts, the approximate wall sources and the assumed temperature dependence of the Case I shift. The data contain no direct HPCE measurement. The reconstructed bulk rates differ from Novelli's Table 2.

[![SAPHIR chamber observations and M2, M3, LIM1 and LIM2 time series](results/study/plots/leuven.png)](results/study/plots/leuven.pdf)

The [plot gallery](docs/plots.md) shows the archived runs. To generate your own figures and offline reports, run `make campaign OUT=results/repeat` and open `results/repeat/README.md`. The measured EDF files, full trajectories and run archives stay local.

## Choose a model

| Model file | What it runs |
|:--|:--|
| [mcm](models/mcm.nml) | Original York chemistry under the common chamber forcing |
| [novelli_mcm](models/novelli_mcm.nml) | MCM with the Novelli photolysis and di-HPCARP changes |
| [m0](models/m0.nml), [m1](models/m1.nml), [m2](models/m2.nml), [m3](models/m3.nml) | [Novelli et al. (2020)](https://acp.copernicus.org/articles/20/3333/2020/) variants from Tables S2–S5 |
| **[lim1](models/lim1.nml)** | Leuven Isoprene Mechanism 1 on MCM as tested in Fig. S5. Uses Table S8 exchange and Peeters et al. (2014) H shifts |
| **[lim2](models/lim2.nml)** | Leuven Isoprene Mechanism 2, the default. Revised first-generation Z-δ peroxy shifts and equilibria, explicit allyl + O₂ capture, α/γ fractions, HPALD, di-HPCARP and γ5 epoxide chemistry |
| [tier2_branching](models/tier2_branching.nml) | The earlier reduced Python study's rounded anchors and branching applied to the detailed network |

The [full catalogue of 18 files](models/README.md) includes controls for exchange, temperature, capture, γ5 and the Case II RCCSD(T) and UCCSD(T) calculations. The [chemical sources and equations](docs/chemistry.md) identify the original SI tables and manuscript version.

| LIM2 input or output | Case I · 1-OH, C1 | Case II · 4-OH, C4 |
|:--|--:|--:|
| First-generation Z-δ peroxy 1,6-H at 298 K, s⁻¹ | 0.77 | 6.12 |
| Post-shift allyl + O₂ at 300 K, cm³ molecule⁻¹ s⁻¹ | 2.4 × 10⁻¹¹ | 1.3 × 10⁻¹¹ |
| α / γ capture | 85% / 15% | 50% / 50% |
| γ5 fraction **within γ** at 300 K, 760 Torr | 0.02% | 2.5% |
| HPALD / di-HPCARP / HPCE per captured allyl | 85% / 14.997% / 0.003% | 50% / 48.75% / 1.25% |

The main file uses the V3 manuscript text for Case I. [lim2_fig3](models/lim2_fig3.nml) tests the approximate 0.25% figure reading. Case I uses the LIM1 curve rescaled to a single 298 K rate. Case II uses the supporting tables with tunnelling over 280–320 K.

## Build and run

The workstation Makefile selects `~/.venvs/science/bin/python` when available. Run from this directory. Use another `OUT` to preserve the supplied reports.

```sh
make -j4
make list
make rates MODEL=lim2
make species
make run MODEL=lim2 CONFIG=config/example.yaml OUT=results/sandbox
make leuven OUT=results/repeat JOBS=3
make study OUT=results/repeat JOBS=3
make reports OUT=results/repeat
```

The example has two isoprene feeds and an NO pulse. It works without chamber files. The other commands use the adjacent `../Novelli_data` tree. The EDF path in a YAML file is relative to that file. Use `--edf /path/to/experiment.edf` for a single run elsewhere. Use the configuration for the corresponding date.

| Command | Action and output location |
|:--|:--|
| `make paper` | Build the reference PDF and portable LaTeX ZIP under `report/` from checked-in sources and figures. No EDF files or chemical solver needed |
| `make check-paper` / `make paper-assets` | Check the numeric table rows or regenerate the rows and four compact plots from the reference summaries |
| `make paper-runs JOBS=3` | After `make campaign`, add the loss calculation and nominal-dose sensitivity and control runs, then verify both campaigns |
| `make run MODEL=mcm` | Run one model in `run/`. Also accepts `MODEL="lim1 lim2"` |
| `make leuven` | Compare M2, M3, LIM1 and LIM2 in `leuven/` |
| `make compare` | Run the 15 presets listed in [the main configuration](config/novelli.yaml) in `compare/` |
| `make study` | Same comparison plus both Leuven sensitivity studies in `study/`. Select one with `MODEL=lim2` |
| `make forcing` | Run both Leuven mechanisms across four alternate HONO levels and three alternate feed durations under `forcing/` |
| `make controls` | Compare LIM2 to constant shift and native equilibrium controls in `assumptions/` |
| `make plots` | Recompute scores and plots from archived `study/` inputs and trajectories |
| `make campaign JOBS=3` | Reproduce the nine main runs, seven additional chamber input comparisons, convergence checks and both cross-run reports. Requires all three EDF files. The earlier Python comparison uses its saved CSVs if available |
| `make reports` | Rebuild the two PDFs and results index using the standard study and available companion runs |
| `make verify-campaign` | Check all recorded files, common trajectories, sample pairing, product closure and sensitivity tables for the complete standard suite |
| `make bulk-check` | Sweep a common peroxy sink at eight temperatures for comparison with the original LIM1 SI |
| `make convergence` | Test forcing spacing, solver tolerances and paired γ5 responses at two resolutions |
| `make bundle` | Package model files, a consolidated rate table and the portable source tree |
| `make pack-results` | Package the completed reports and recorded run files locally |

For arbitrary model lists, species and sensitivity selections, use the Python command in an environment with [these dependencies](requirements.txt). On this workstation first run `source ~/.venvs/science/bin/activate`. The system Python lacks pandas.

```sh
python3 kiste.py --models mcm novelli_mcm m0 m1 m2 m3 lim1 lim2 \
  --study lim1 lim2 --species OH HO2 C5H8 CISOPAO2 CISOPCO2 C5HPALD1 C5HPALD2 HPCE1 HPCE4 \
  --out results/my_comparison --jobs 3
python3 kiste.py --replot results/my_comparison
```

## Installation on another machine

The portable source archive generated by `make bundle` contains the Fortran kernel. With the original reaction graph it builds using GNU Make, gfortran and Python 3.10+ without an installed KPP. For a checkout without the bundled kernel, or when changing the reaction graph, use [KPP 3.1.1](https://kpp.readthedocs.io/). The Makefile looks on PATH and in `~/Programs/KPP`. Set `KPP_HOME` to its installation root when necessary. If a local binary lacks libfl, the build can use a C compiler and the installed KPP scanner and parser sources to make a local binary in the build directory.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
make -j4 PYTHON=.venv/bin/python
make -j4 test PYTHON=.venv/bin/python
make -j4 debug PYTHON=.venv/bin/python
```

The tests use separately compiled original KPP sources to check every York reaction flux and species derivative. They also check exchange, both case inputs, product closure, the RO₂ balance, sparse Jacobian, timing, dilution and instrument sampling. SAPHIR data tests skip when the external datasets are absent. `make demo` builds the [original minimal example](docs/original-example.md) in `build/demo/`.

## File guide and archives

* [Worked guide](readm.md) covers changing parameters and events, choosing species, file formats, output units and troubleshooting.
* [Model catalogue](models/README.md), [chemical derivation](docs/chemistry.md) and [chamber data guide](docs/chamber.md) provide the input reference and provenance.
* `make bundle` writes `results/kiste-models.zip` and `results/kiste-source.zip`. The [editable models](models/README.md) come with the [rate table](results/reference_rates_all.csv) and species list. Both archives omit experimental data and private research papers.
* After a campaign, `make pack-results` writes `results/kiste-reports.zip` and `results/kiste-study.zip`. For the reference `results/` folder both include the scientific PDF and LaTeX package when present. The full study archive includes the measured series and derived forcing as well as simulations. Check the original data terms before sharing it.
* The original [license](LICENSE), [MCM references](docs/chemistry.md) and source attribution remain in the project.
