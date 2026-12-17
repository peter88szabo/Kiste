# Isoprene oxidation at low NO

**[Read the report](kiste.pdf)** · **[Download the editable LaTeX package](kiste-latex.zip)** · [Manuscript](kiste.tex) · [Generated table rows](tables.tex) · [Offline comparison](lim2-explorer.html)

**[Pages 42–44](kiste.pdf#page=42) isolate the Case II update on M3.** With the inferred amounts, replacing only the Case II rate and equilibrium lowers all seven errors. Applying the remaining Case I and product changes reverses most of those gains. The [Markdown analysis](../docs/lim2_effects.md) links to the controls and injection windows. The [two-page comparison](../results/reports/m3_diagnostics.pdf) contains the UCC and RCC time series.

This is the reference analysis of the July 2016 SAPHIR experiments in [Novelli et al. (2020)](https://acp.copernicus.org/articles/20/3333/2020/). It distinguishes York MCM, the Novelli background, M0–M3 and the two Leuven Isoprene Mechanisms. LIM2 uses the V3 text value for Case I, 0.02% of the γ branch. The alternative figure reading has its own test.

## Reading guide

| Pages | What to look for |
|:--|:--|
| [1–2](kiste.pdf#page=1) | Findings, scope and linked contents |
| [3–6](kiste.pdf#page=3) | Reaction diagram, model definitions, Case I and II rate inputs and conditional yields |
| [7–9](kiste.pdf#page=7) | Chamber inputs, measured and inferred quantities, observation operators and scores |
| [10–16](kiste.pdf#page=10) | Seven signals, the three injections, the nominal-dose comparison across days and the earlier Python run |
| [17–22](kiste.pdf#page=17) | Primary peroxy loss, model changes in stages, products, the bulk-rate discrepancy and OH regeneration |
| [23–30](kiste.pdf#page=23) | Sensitivity to first-generation shifts, exchange, temperature dependence, delivery, α/γ capture, HPALD, γ5 and later chemistry |
| [31–35](kiste.pdf#page=31) | Measured time series, error differences, Z/β supply and replacement design |
| [36–41](kiste.pdf#page=36) | Allocation of model differences by reaction group and isomer, plus the UCC/RCC comparison |
| [42–44](kiste.pdf#page=42) | Case II shift alone, isolated changes on M3 and three-day checks |
| [45–48](kiste.pdf#page=45) | Removing shifts, slowing exchange, interacting rates, net HPALD at fixed HPCE and radical production |
| [49–51](kiste.pdf#page=49) | Reactions responsible for changes in mean OH and individual GC components |
| [52–54](kiste.pdf#page=52) | Dose and HONO tests, late OH and numerical checks of the epoxide effect |
| [55](kiste.pdf#page=55) | Conclusions and measurements to prioritize |
| [56–60](kiste.pdf#page=56) | Reproduction steps, supplementary scores, solver checks, data and references |
| **[61–62](kiste.pdf#page=61)** | Six main findings, four condensed tables, the scientific conclusion and three research priorities |

[![OH agreement and fractions of primary peroxy loss](figures/overview.png)](figures/overview.pdf)

## Edit and compile

For a standalone copy, extract [kiste-latex.zip](kiste-latex.zip) and compile `kiste.tex`. The archive has both TeX files and the 21 vector plots. The reaction diagram is drawn directly in TikZ. The references are in the main file. The same ZIP can be imported as a LaTeX project with pdfLaTeX as compiler.

```sh
latexmk -pdf -halt-on-error kiste.tex
```

With a full checkout, run `make paper` from the repository root. It builds in `build/paper/`, copies the PDF to this folder and recreates the portable ZIP with Python's standard library. The source finds its figures here and in the two result folders. The included PDF requires no software beyond a PDF reader.

The build was tested with TeX Live 2023, pdfLaTeX and latexmk. Use a TeX installation with the recommended and extra LaTeX packages, PGF/TikZ, Palatino math, TeX Gyre Heros and Latin Modern fonts. No shell escape, BibTeX, Biber, chamber data or solver is needed for typesetting.

## Recreate the tables and plots

The tables and ten comparison plots read the checked-in aggregate CSVs. The other eleven vector plots come from the original chamber and sensitivity runs in [the plot gallery](../docs/plots.md). The [interactive page](lim2-explorer.html) embeds the saved responses and the namelists. Download it and open it locally. Select M3 to isolate the Case II rate and equilibrium or compare the full models against any of eight references.

```sh
make check-effects
make check-paper
make paper-assets
make paper
```

`make check-effects` checks the matched runs and M3 controls. `make check-paper` checks the generated numeric rows and the interactive page. `make paper-assets` uses the [project Python packages](../requirements.txt) to write `tables.tex`, ten PDF/PNG pairs and the HTML file. `make explorer` updates only the HTML. These targets use the reference `results/` folder. The explanatory text and model definitions are edited in `kiste.tex`. When adapting the report to a different experiment, review those passages, the rows selected by [paper_assets.py](../tools/paper_assets.py) and the original figures together.

## Repeat the additional chemistry runs

For simulation prerequisites and EDF paths see the [worked guide](../readm.md). To preserve the archived study, use the same new output folder for the campaign, paired runs and checks.

```sh
make campaign OUT=results/repeat JOBS=3
make paper-runs OUT=results/repeat JOBS=3
make effects OUT=results/repeat JOBS=3
make check-effects OUT=results/repeat
```

The second command combines the standard runs, extra sensitivity trials and flux budgets. The third includes `make m3-compare` and the matched chemical and chamber inputs. It reuses calculations with identical inputs and solver. The [comparison guide](../docs/lim2_effects.md) explains how to rerun an individual hybrid.

* [Primary peroxy losses](../results/reports/peroxy_fates.csv) come from [peroxy_fates.py](../tools/peroxy_fates.py). It checks that all common diagnostics match the original eleven trajectories. The 6- and 7-species denominators are compared on the 385 measured rows. Volumetric loss columns are gross ppbv equivalents. The H-shift fraction excludes redissociation, dilution and secondary peroxy species.
* [Nominal sensitivity scores](../results/nominal_sensitivity/sensitivity_scores.csv), [LIM1 responses](../results/nominal_sensitivity/lim1/sensitivity.csv), [LIM2-UCC responses](../results/nominal_sensitivity/lim2/sensitivity.csv) and [LIM2-RCC responses](../results/nominal_sensitivity/lim2_rcc/sensitivity.csv) use the logged amounts. Compare with [inferred-dose scores](../results/study/sensitivity_scores.csv). Each perturbation uses its own dose-matched baseline. The [paired figure](figures/tradeoffs.pdf) shows the sign changes.
* [Nominal temperature and exchange controls](../results/nominal_controls/scores.csv) use the same first-generation options as the [inferred controls](../results/assumptions/summary.csv). Their baselines agree with the corresponding standard runs.
* The [campaign verifier](../tools/verify_campaign.py) checks 116 baseline trajectories including repeated baselines, 230 perturbations, 1,610 paired instrument scores, and the reaction balance. It can be rerun with `python3 -m tools.verify_campaign --paper --out results/repeat` using the project Python environment.
* [Reaction budgets](../results/reports/reaction_budget.csv) check seven stoichiometric sums at the original 385 minutes of 22 trajectories. [OH differences](../results/reports/oh_difference.csv) allocate the change in mean OH to sources, losses and the chemical derivative.
* The [matched runs](../results/effects/runs.csv) comprise 2,310 trajectories. [Effects by group and case](../results/effects/effects.csv) give 32 decompositions. The [chamber grid](../results/effects/chamber_grid.csv) has 300 entries including repeated endpoints. The separate [M3 controls](../results/effects/m3_direct.csv) cover 20 trajectories across four schedules, with [420 interval comparisons](../results/effects/m3_windows.csv).

The main literature, instrument assumptions and working inputs are documented in the [chemistry](../docs/chemistry.md) and [chamber](../docs/chamber.md) notes. The original measurements, raw time series and unpublished source documents are absent from the portable LaTeX package.
