# Isoprene oxidation at low NO

**[Read the report](kiste.pdf)** · **[Download the editable LaTeX package](kiste-latex.zip)** · [Manuscript](kiste.tex) · [Generated table rows](tables.tex)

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
| [31](kiste.pdf#page=31) | Conclusions and measurements to prioritize |
| [32–35](kiste.pdf#page=32) | Reproduction steps, supplementary scores, solver checks, data and references |

[![OH agreement and fractions of primary peroxy loss](figures/overview.png)](figures/overview.pdf)

## Edit and compile

For a standalone copy, extract [kiste-latex.zip](kiste-latex.zip) and compile `kiste.tex`. The archive has both TeX files and the 13 vector plots. The reaction diagram is drawn directly in TikZ. The references are in the main file. The same ZIP can be imported as a LaTeX project with pdfLaTeX as compiler.

```sh
latexmk -pdf -halt-on-error kiste.tex
```

With a full checkout, run `make paper` from the repository root. It builds in `build/paper/`, copies the PDF to this folder and recreates the portable ZIP with Python's standard library. The source finds its figures here and in the two result folders. The included PDF requires no software beyond a PDF reader.

The build was tested with TeX Live 2023, pdfLaTeX and latexmk. Use a TeX installation with the recommended and extra LaTeX packages, PGF/TikZ, Palatino math, TeX Gyre Heros and Latin Modern fonts. No shell escape, BibTeX, Biber, chamber data or solver is needed for typesetting.

## Recreate the tables and plots

The reference tables and four additional figures read the checked-in aggregate CSVs. The other nine vector figures are the original time series and sensitivity figures in [the plot gallery](../docs/plots.md).

```sh
make check-paper
make paper-assets
make paper
```

`make check-paper` verifies the generated numeric rows against the reference study. `make paper-assets` uses the [project Python packages](../requirements.txt) to write `tables.tex` and the four PDF/PNG pairs. These targets use the reference `results/` folder. The explanatory text and model definitions are edited in `kiste.tex`. When adapting the report to a different experiment, review those passages, the rows selected by [paper_assets.py](../tools/paper_assets.py) and the original figures together.

## Repeat the additional chemistry runs

For simulation prerequisites and EDF paths see the [worked guide](../readm.md). To preserve the archived study, use the same new output folder for both commands.

```sh
make campaign OUT=results/repeat JOBS=3
make paper-runs OUT=results/repeat JOBS=3
```

The second command checks the original study, then the added calculations as a combined suite. If the main campaign is already complete, only `make paper-runs` with its matching `OUT` is needed. The additional runs have plotting disabled. Their plots are computed from the aggregate tables.

* [Primary peroxy losses](../results/reports/peroxy_fates.csv) come from [peroxy_fates.py](../tools/peroxy_fates.py). It checks that all common diagnostics match the original nine trajectories. The 6- and 7-species denominators are compared on the 385 measured rows. Volumetric loss columns are gross ppbv equivalents. The H-shift fraction excludes redissociation, dilution and secondary peroxy species.
* [Nominal sensitivity scores](../results/nominal_sensitivity/sensitivity_scores.csv), [LIM1 responses](../results/nominal_sensitivity/lim1/sensitivity.csv) and [LIM2 responses](../results/nominal_sensitivity/lim2/sensitivity.csv) use the logged amounts. Compare with [inferred-dose scores](../results/study/sensitivity_scores.csv). Each perturbation uses its own dose-matched baseline. The [paired figure](figures/tradeoffs.pdf) shows the sign changes.
* [Nominal temperature and exchange controls](../results/nominal_controls/scores.csv) use the same first-generation options as the [inferred controls](../results/assumptions/summary.csv). Their baselines agree with the corresponding standard runs.
* The [campaign verifier](../tools/verify_campaign.py) checks 99 baseline trajectories including repeated baselines, 146 perturbations, 1,022 paired instrument scores, and the reaction balance. It can be rerun with `python3 -m tools.verify_campaign --paper --out results/repeat` using the project Python environment.

The main literature, instrument assumptions and working inputs are documented in the [chemistry](../docs/chemistry.md) and [chamber](../docs/chamber.md) notes. The original measurements, raw time series and unpublished source documents are absent from the portable LaTeX package.
