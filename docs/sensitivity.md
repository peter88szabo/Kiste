# Interpreting the sensitivity experiments

The [scientific report](../report/kiste.pdf) discusses the sensitivity tests on pages 24–34. [Why the mechanisms differ](lim2_effects.md) explains the separate contributions of rate, equilibrium and product changes relative to LIM1, M1–M3, Caltech, MCM and the Tier-2 split. Unless otherwise specified, LIM2 refers to **LIM2-UCC**. The [LaTeX package](../report/kiste-latex.zip) includes the figures and the editable text.

[Illustrated report](../results/reports/sensitivity.pdf) · [LIM1 responses](../results/study/lim1/sensitivity.csv) · [LIM2-UCC responses](../results/study/lim2/sensitivity.csv) · [LIM2-RCC responses](../results/study/lim2_rcc/sensitivity.csv) · [Paired instrument errors](../results/study/sensitivity_scores.csv)

## What is most visible in the low-NO chamber?

For the inferred 20 July doses, doubling the Case I intrinsic 1,6-H rate in LIM2-UCC raises mean OH by **13.37%**. The Case II effect is **1.95%**. The corresponding RCC changes are 13.57% and 2.72%. Doubling Case I reduces OH error in both models. It raises the GC product error by 5.14 percentage points in UCC and lowers it by 0.92 points in RCC. Doubling Case II reduces both errors in both models. An OH fit alone provides limited separation between shifts and exchange.

Both models use the [Case I Eckart estimate and provisional equilibrium](case_i.md) at 298 K. The [controlled comparison](../results/effects/case_i.csv) changes the rate and equilibrium one at a time, then together. The OH error falls by 2.28 points with the new rate alone and rises by 2.98 points with the new equilibrium alone in UCC. Using both raises it by only 0.36 points. The effects therefore depend on which equilibrium is used in the test.

![LIM2 doubled shift trials compared to the measured time series](../results/study/plots/lim2_hshift_traces.png)

The complete [study](../results/study/figures.pdf) compares 15 baseline mechanisms. Within the study, LIM1 has 27 perturbation tests from 31 extra solver trajectories. Both LIM2 variants have 38 tests each from 42 extra trajectories per variant. A centered test takes two runs. Each standard response table includes 93 quantities. The [Fortran routine](../src/sensitivity.f90) starts each trial from the same initial conditions, recomputes all chemical feedbacks and resets the mechanism before the next change.

## Two different comparisons

**Change in the model mean.** `sensitivity.csv` uses the same 385 one-minute analysis rows for each model output. A centered definition follows the earlier Tier-2 calculation. For the intrinsic rate the low and high inputs are 0.99 and 1.01 times the selected value. For α they differ from the selected fraction by ±0.01, with the opposite change in γ. For a baseline mean B, lower mean L and upper mean H, the reported local change in percent is `50 (H − L) / B`. This approximates the response to a +1% rate change or a +1 percentage point change in α.

A one-sided test instead reports `100 (H − B) / B` with L set to B. The columns `reference_input`, `low_input` and `high_input` record the actual values. A factor starts at 1 for the chosen file. A yield is a fraction. The HCHO wall rate is in ppbv h⁻¹. A zero baseline leaves the percent response blank. Inspect the absolute means for new products that start from zero.

**Change in agreement with measurements.** `sensitivity_timeseries.csv` saves the seven comparison signals, two HPALDs and two HPCEs on each analysis row for every trial. Python applies a separate mask for each instrument. If y is the vector of valid measurements and f the predictions at those times, `NMAE = Σ|f − y| / Σ|y|`. In `sensitivity_scores.csv` the column `delta_nmae_pp` gives `100 (NMAE_trial − NMAE_baseline)` in percentage points. A negative value means a smaller error. The 805 rows in the supplied study are 115 trajectories × 7 measured signals. There are no HPCE or isomer-specific HPALD observations here.

| Mechanism and doubled shift | OH mean (%) | OH error (pp) | HO₂* error (pp) | RO₂* error (pp) | kOH error (pp) | Isoprene error (pp) | Product error (pp) | ΔCO error (pp) |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| LIM1, Case I | +14.38 | −4.36 | −3.58 | −1.62 | −0.71 | −10.41 | −13.42 | −8.34 |
| LIM1, Case II | +1.01 | −0.40 | −0.28 | −0.13 | −0.17 | −0.96 | −1.67 | −0.71 |
| LIM2-UCC, Case I | +13.37 | −3.33 | −4.71 | −1.47 | −0.04 | −7.72 | +5.14 | −6.90 |
| LIM2-UCC, Case II | +1.95 | −0.61 | −0.54 | −0.27 | −0.19 | −1.68 | −2.90 | −1.39 |
| LIM2-RCC, Case I | +13.57 | −3.63 | −4.75 | −1.48 | −0.43 | −8.77 | −0.92 | −7.01 |
| LIM2-RCC, Case II | +2.72 | −0.90 | −0.74 | −0.36 | −0.33 | −2.45 | −4.40 | −1.93 |

The contrast between the two families follows from the evolving Z-δ peroxy population. Doubling the UCC Case I rate lowers its mean Z concentration by 23.9% and increases mean flux by 51.5%. Doubling Case II lowers its mean Z by 46.5% and increases mean flux by only 7.0%. Eliminating the Case II route entirely raises OH error by 13.76 points. The active pathway carries a large flux even though small increases in its rate provide little further conversion. [See the switch-off controls](../results/effects/controls.csv).

There are 314 OH samples but only 12 GC samples for the product signal. The changes above describe the observed times in this experiment. They are one-at-a-time tests with no uncertainty weights, parameter optimization or independent validation.

## Does a rate change still help with nominal doses?

The [nominal-dose repeat](../results/nominal_sensitivity/sensitivity_scores.csv) repeats the same 115 perturbations with 4.3, 4 and 4 ppbv at the logged times. Both dose conventions use 120 s feeds and the same effective HONO. Each error change is relative to the baseline for that dose convention.

| Input doubled | OH mean, inferred | OH mean, nominal | Product NMAE change, inferred | Product NMAE change, nominal |
|:--|--:|--:|--:|--:|
| UCC Case I shift | +13.37% | +11.75% | +5.14 pp | +18.01 pp |
| UCC Case II shift | +1.95% | +1.66% | −2.90 pp | +2.74 pp |
| RCC Case I shift | +13.57% | +11.92% | −0.92 pp | +18.25 pp |
| RCC Case II shift | +2.72% | +2.32% | −4.40 pp | +3.81 pp |

Both shifts increase OH and reduce mean products with either dose assumption. For UCC Case II the same decrease of about 3.3% in products improves the fit with inferred amounts and worsens it with nominal amounts. The baseline product ratio is 1.077 for inferred amounts and 0.829 for nominal amounts. A preference for a larger Case II rate based on product agreement alone would therefore depend on the assumed doses.

[![How the change in paired NMAE depends on isoprene delivery](../report/figures/tradeoffs.png)](../report/figures/tradeoffs.pdf)

The [additional controls](../results/nominal_controls/scores.csv) show a related trade-off. Preserving York Z/β with the LIM2 shifts brings the nominal OH ratio to 1.058 and the product ratio to 0.564. Holding the Case I rate fixed at 1.198045 s⁻¹ gives 0.804 and 0.996 respectively. The [report guide](../report/README.md) shows how to reproduce both sets.

## First-generation shift versus Z/β exchange

The instantaneous 1,6-H flux is `k₁,₆ [Z]`. Raising the intrinsic rate or increasing the available Z population can therefore produce nearly the same flux. The equilibrium perturbation doubles the prescribed Z/β ratio by halving one reverse rate. The absolute O₂ addition rates and the β redissociation are held fixed. The Z and β populations continue to evolve.

![LIM2 response to changing either the first-generation rate or equilibrium](../results/reports/shift_exchange.png)

For each signal, let a equal the doubled-rate trace minus the baseline and b equal the doubled-equilibrium trace minus the baseline. At the valid sampling times, `100 RMS(a − b) / RMS(a)` measures their mismatch. The [response comparison](../results/reports/shift_exchange.csv) also gives the individual RMS amplitudes and the cosine of the two vectors. For LIM2 the OH mismatch is 0.73% in Case I and 1.27% in Case II. The product mismatches are 0.54% and 0.39%. The close agreement is specific to these finite perturbations and the common forcing. An independent equilibrium constraint or an isomer-specific measurement would help separate the two influences.

## Second generation and γ5

For LIM1, α is the direct HPALD yield. For LIM2 it is the fraction captured at the α site. The three following operations answer different questions.

1. Increase α while reducing γ. For Case I, increasing α from 0.85 to 0.95 reduces Case I HPCE by about two thirds. Mean OH changes by −0.190%.
2. Keep the site fractions fixed and reduce the conditional HPALD yield from α capture from 1 to 0.9. This changes LIM2 OH by −1.92% for Case I and −1.53% for Case II. The unassigned remainder has no additional radical chemistry.
3. Redistribute the γ products between di-HPCARP and HPCE + OH. Case I tests use 0, 0.01%, 0.25% and 0.7% of γ around the 0.02% V3 text value. Case II tests use 0, 1% and 6% around 2.5% of γ. The trial with 0.25% increases Case I HPCE by a factor of 12.5 and changes mean OH by −0.0021%. Across the single-site γ5 alternatives, the largest absolute OH error change is about 0.014 percentage points.

![Changes in LIM2 products from adjusting capture and selectivity](../results/study/plots/lim2_yields.png)

![Conditional γ5 tests in the two families](../results/study/plots/lim2_gamma5.png)

The [paired convergence check](../results/convergence_gamma5.csv) repeats the Fig. 3 and both-sites-off contrasts against the text baseline. With a 10 s forcing interval the mean OH changes are −0.002119% and −0.035797% respectively. At 2 s and tenfold tighter solver tolerances they are −0.002107% and −0.035773%. These comparisons assess numerical stability of the differences. The γ5 pathway remains indirect and weakly expressed in the measured radical signals. HPCE predictions depend on the assumed loss rate.

## Downstream chemistry and wall sources

The later-chemistry trials double selected reaction groups separately. They include HPALD photolysis and OH loss by isomer, di-HPCARP decomposition, MVK/MACR and related C₄ compounds, ISOPOOH, IEPOX, subsequent carbonyl photolysis and OH reactions, and HCHO + OH. See `build/gen/rate_groups.csv` for detailed membership after building. Doubling combined HPALD photolysis raises mean LIM2 OH by 8.66%. Doubling later carbonyl OH loss lowers it by 9.54%. The HCHO wall-source scan uses 0, 0.30, 0.60, 1.20 and 1.80 ppbv h⁻¹ referenced to J(NO₂) = 0.005 s⁻¹. The 0.30 case is the common baseline.

![LIM2 product response matrix](../results/study/plots/lim2_product_sensitivity.png)

The [constant-rate and equilibrium controls](../results/assumptions/figures.pdf) examine extrapolation to this warm experiment. The [low-NO analysis](low_no.md) also compares dose choices, instrument scores, temperature dependence and bulk-rate definitions. The missing chamber-specific HONO and HCHO source fits limit the interpretation of absolute agreement.

## How sensitive is the comparison to chamber inputs?

The [additional forcing trials](../results/reports/forcing_sensitivity.csv) keep the inferred isoprene amounts and logged starts fixed. Both mechanisms use each common HONO concentration or each common duration. The 120 s feed with the effective HONO from Tier-2 is the shared reference. `make forcing` generates the seven alternate runs, and `make reports` compiles the comparison with the main `study`.

![Effect of varying effective HONO or duration on LIM1 and LIM2 errors](../results/reports/forcing_sensitivity.png)

For LIM2, changing the rectangular feed from instantaneous to 300 s at the logged times changes the mean OH ratio from 0.7902 to 0.7891. The isoprene ratio changes from 1.199 to 1.241. The effective HONO multipliers 0, 0.5, 1, 1.5 and 2 give OH ratios of 0.594, 0.692, 0.789, 0.886 and 0.983. At twice the effective HONO, OH NMAE still amounts to 28.9%. The mean ratio alone hides timing and amplitude errors. The experiment has no independent HONO observation, so these scenarios cannot establish a preferred value. [OH regeneration](low_no.md#oh-regeneration-and-the-common-primary-source) depends on the same source.

The [25-setting grid](../report/figures/chamber_grid.pdf) varies the common HONO concentration and the three delivered amounts together. UCC has smaller OH error than LIM1 at 24 of the 25 settings, and smaller error than M3 at four. The [full matched analysis](lim2_effects.md) also separates the effect of intrinsic rates from that of the other O₂ exchange rates.

## Repeat or adapt the analysis

```sh
make study OUT=results/sensitivity_repeat JOBS=3
make reports OUT=results/sensitivity_repeat
python3 kiste.py --models lim1 lim2-ucc lim2-rcc --study lim2-ucc lim2-rcc --doses logged \
  --out results/sensitivity_logged --jobs 2
```

Read one set of trial results with pandas.

```python
import pandas as pd

s = pd.read_csv("results/study/sensitivity_scores.csv")
keep = (s.model == "lim2") & (s.kind == "factor") & s.parameter.isin(["k16_C1", "k16_C4"])
print(s.loc[keep].pivot(index="parameter", columns="metric", values="delta_nmae_pp"))
```

Use a distinct [model file](../models/README.md) to test arbitrary absolute values. Run `--study` on that file to center a new set of comparisons on it. Centered α tests are skipped when the interval would extend outside 0–1. A γ5 trial that would exceed the available γ budget is skipped as well.
