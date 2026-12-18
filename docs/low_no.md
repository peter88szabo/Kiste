# Low-NO SAPHIR comparison

The [scientific report](../report/kiste.pdf) discusses all mechanisms and individual signals. The [matched comparisons and reaction budgets](lim2_effects.md) explain the differences from LIM1, M0–M3, Caltech, Tier-2 and both MCM references. LIM2 alone denotes the recommended **LIM2-UCC** calculation. Pages 18–23 cover peroxy losses, gross product formation, bulk rates and OH regeneration. Pages 24–34 compare the sensitivity tests, including their dependence on the dose assumptions.

[Chamber report (PDF)](../results/reports/chamber.pdf) · [Sensitivity report (PDF)](../results/reports/sensitivity.pdf) · [Plot gallery](plots.md)

**What improves with LIM2?** With the inferred 20 July amounts, LIM2-UCC lowers all seven errors relative to LIM1. OH NMAE falls from 35.45% to 33.41% and the combined product error falls from 19.04% to 10.14%. LIM2-RCC gives 34.03% and 13.20%, respectively. RCC improves six signals over LIM1 and has a slightly larger ΔCO error (29.84% versus 29.74%). M3 gives smaller errors than UCC for six signals and smaller errors than RCC for all seven.

**Did the new Case I pair help?** The [paired controls](case_i.md#changes-against-saphir-and-m3) give a more specific answer. At the earlier equilibrium, the Eckart rate alone lowers UCC OH error from 33.05% to 30.77%. The smaller equilibrium ratio offsets that gain and brings OH error to 33.41%. The earlier pair was closer to all seven measurements with inferred feeds. With logged amounts on the same day the GC error falls from 19.01% to 17.13% after both updates. [Compare the time series with M3](../results/reports/case_i_chamber.pdf).

This assessment uses [config/novelli.yaml](../config/novelli.yaml), the Case I seven-path Eckart sum of 1.198045 s⁻¹, the provisional reported Z/β of 0.005 at 298 K and V3's 0.02% γ5 yield within Case I γ capture. `make study JOBS=3` reproduces the main comparison and three sensitivity analyses. `make campaign JOBS=3` includes the other days and alternate injection assumptions. The [plot gallery](plots.md) links to the full 15-model results.

![SAPHIR traces and predictions from M2, M3, LIM1 and LIM2](../results/study/plots/leuven.png)

## Comparison with measurements

The table gives model mean divided by observed mean, using exactly the valid times for each instrument. Unity indicates agreement of the two means. The product signal represents MVK + MACR + all ISOPOOHs. The [score table](../results/study/scores.csv) also reports the time-resolved errors and correlations.

| Model | OH | HO₂* | RO₂* | kOH | Isoprene | Product | ΔCO |
|---|---:|---:|---:|---:|---:|---:|---:|
| York MCM | 0.597 | 0.709 | 0.663 | 1.083 | 1.472 | 1.588 | 0.587 |
| Novelli MCM | 0.575 | 0.696 | 0.652 | 1.099 | 1.504 | 1.605 | 0.567 |
| M0 | 0.363 | 0.595 | 0.627 | 1.270 | 2.019 | 1.734 | 0.359 |
| M1 | 0.584 | 0.685 | 0.654 | 1.096 | 1.484 | 1.534 | 0.597 |
| M2 | 0.805 | 0.760 | 0.696 | 1.005 | 1.184 | 1.035 | 0.816 |
| M3 | 0.813 | 0.832 | 0.698 | 1.011 | 1.195 | 1.027 | 0.738 |
| LIM1 | 0.745 | 0.759 | 0.686 | 1.028 | 1.260 | 1.173 | 0.733 |
| LIM2-RCC | 0.774 | 0.794 | 0.692 | 1.022 | 1.233 | 1.110 | 0.732 |
| LIM2-UCC | 0.789 | 0.799 | 0.694 | 1.017 | 1.216 | 1.077 | 0.747 |

The LIM2-UCC run gives 4.63 × 10⁶ molecules cm⁻³ at the OH sample times compared with 5.87 × 10⁶ observed. The correlation is 0.65. The HO₂* and RO₂* time series correlate at 0.96 and 0.92 even though their mean signals are low. Among the displayed runs, M3 gives closer mean OH, HO₂* and product signals, while M2 gives closer kOH, isoprene and ΔCO. These comparisons do not establish which mechanism is correct.

The inferred doses of 4.824, 5.192 and 5.536 ppbv are larger than the nominal log entries of 4.3, 4 and 4 ppbv. Using the latter with the same 120 s duration changes the LIM2 OH ratio from 0.789 to 0.893, kOH from 1.017 to 0.814, isoprene from 1.216 to 0.871 and product from 1.077 to 0.829. Using instantaneous Tier-2 pulses with the inferred amounts gives OH 0.787 and kOH 1.028. The [chamber notes](chamber.md) state which inputs were measured or inferred.

```sh
python3 kiste.py --models mcm novelli_mcm m0 m1 m2 m3 lim1 lim2 lim2_rcc caltech tier2_branching m0_normalized --doses logged --jobs 3 --out results/repeat/logged
python3 kiste.py --models mcm lim1 tier2_branching caltech m3 lim2 --doses tier2 --jobs 3 --out results/repeat/tier2
```

The [injection-window scores](../results/study/injection_scores.csv) separate the time between consecutive isoprene starts. The third window ends at the last measurement. The LIM2-UCC OH ratios are 0.774, 0.779 and 0.842, while product ratios increase from 0.969 through 1.064 to 1.144. These intervals include carryover. They cannot isolate the chemical fate of a single labelled dose.

## Comparing delivery schedules and experiments

The dashed and dash-dotted curves below show how dose amounts and timing change the LIM2 comparison. The first pair of schedules starts each finite addition at the corresponding log entry. The pulse calculation uses the reduced Python model's anchor times.

![Three isoprene delivery schedules](../results/reports/delivery.png)

For a like-for-like check across days, the [18 July](../results/day18/figures.pdf), [19 July](../results/day19/figures.pdf) and [20 July](../results/logged/figures.pdf) transfer runs all use the nominal amounts over 120 s. Each ratio uses the model's values at the instrument's valid samples.

| July 2016 | Mean NO, pptv | OH LIM1 | OH LIM2 | HO₂* LIM2 | RO₂* LIM2 | kOH LIM2 | Product LIM2 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 18 | 291 | 0.761 | 0.814 | 0.715 | 1.114 | 0.885 | 1.003 |
| 19 | 447 | 0.776 | 0.793 | 0.828 | 1.046 | 0.985 | 1.135 |
| 20 | 126 | 0.854 | 0.893 | 0.756 | 0.633 | 0.814 | 0.829 |

On these three nominal-dose runs, LIM2-UCC lowers OH error relative to LIM1 each day. The product error on 20 July increases from 10.67% to 17.13% under this input convention. M3 has lower OH and HO₂* errors than UCC on all three days. Its OH advantage ranges from 0.27 to 0.45 percentage points. UCC has lower errors for isoprene, the GC sum and ΔCO on all three days. The inferred amounts on 20 July reverse the result for isoprene and the GC sum. The runs retain the same effective HONO and assumed wall source. Earlier conditions are extrapolated and other environmental variables change between days. See [the forcing assumptions](chamber.md#checks-on-18-and-19-july).

## Against the earlier reduced Python run

The [Python comparison](../results/reports/python_comparison.csv) aligns `tier2_lim2_new_branching_timeseries.csv` to the 385 original sample times. The recorded doses match the archived Python input. Each recomputed normalized mean absolute error agrees with `tier2_model_scores.csv` within 10⁻¹⁰ in fractional units. The table shows percentages for the instantaneous-dose comparison only.

| Model | OH | HO₂* | RO₂* | kOH | Isoprene | Product | ΔCO |
|---|---:|---:|---:|---:|---:|---:|---:|
| Earlier reduced Python | 33.3 | 13.7 | 65.2 | 15.5 | 21.5 | 26.1 | 44.0 |
| Earlier branching on MCM | 37.2 | 21.7 | 31.4 | 5.7 | 28.5 | 22.8 | 33.4 |
| LIM2-UCC | 34.7 | 20.1 | 30.7 | 4.5 | 22.2 | 12.1 | 28.9 |

The detailed model improves the RO₂*, kOH, product and ΔCO errors over the earlier reduced model in this comparison. The reduced model gives smaller OH, HO₂* and isoprene errors. The reduced run records a pre-addition value at the exact pulse, whereas Kiste records the post-addition state. Excluding all three exact pulse timestamps for every model gives OH errors of 31.6%, 36.5% and 34.0% in the same row order. The chemistry, treatment of the bath and numerical assumptions also differ.

![Comparison to the reduced Python run with identical injection amounts and times](../results/reports/python.png)

## Products predicted by LIM2

| Model | Mean HPALD I (ppbv) | Mean HPALD II (ppbv) | Mean HPCE I (pptv) | Mean HPCE II (pptv) |
|---|---:|---:|---:|---:|
| LIM2 first generation only | 0.1041 | 0.1506 | 0.0000 | 0.00 |
| LIM2 without HPCE | 0.1757 | 0.1502 | 0.0000 | 0.00 |
| LIM2-RCC | 0.1770 | 0.1417 | 0.0370 | 21.56 |
| LIM2-UCC | 0.1757 | 0.1502 | 0.0371 | 23.12 |
| Fig. 3 sensitivity | 0.1757 | 0.1502 | 0.4636 | 23.12 |

Means use all 385 EDF rows. Predicted HPCE peaks in the main case are 0.0660 and 39.79 pptv. [Gross formation](../results/study/formation.csv) uses channel integrals accumulated by the solver, expressed as equivalent ppbv. From the first logged injection through the last observation, HPCE accounts for **0.741%** of the products of captured post-shift allyls. Case II contributes 99.83% of that HPCE. This differs from both site-specific fractions and from the conditional γ5 probabilities of 0.02% and 2.5%. There is no HPCE measurement in this EDF, and the run assumes dilution as the only HPCE loss.

## Sensitivity

See [the sensitivity analysis](sensitivity.md) for the comparison of LIM1 with LIM2, instrument-specific error changes, and how to reproduce each calculation.

Each row of [sensitivity.csv](../results/study/lim2/sensitivity.csv) identifies a perturbation, its actual input values and the baseline and perturbed window means. A rate input of 1 in the factor tests denotes the selected file's value. The following percentages are changes in the modelled OH mean over all 385 analysis times.

| Perturbation | Case I | Case II |
|---|---:|---:|
| Local change for +1% in 1,6-H rate | +0.1729% | +0.0364% |
| Double 1,6-H rate | +13.37% | +1.95% |
| Local change for +1 percentage point in α | −0.0190% | +0.0602% |
| Double HPALD photolysis for this isomer | +3.97% | +4.72% |
| Set γ5 to zero for this isomer | +0.0002% | −0.0360% |

Replacing the Case I text value by the approximate Fig. 3 value increases Case I HPCE by a factor of 12.5 and changes mean OH by −0.0021%. At the V3 higher Case II bound, 6% of γ, mean OH changes by +0.0504% and ΔCO by −0.7714%. These indirect signals are very small compared with the differences from the data. A change to the wall source from 0.30 to 0.60 ppbv h⁻¹ increases mean ΔCO by about 7.20%. In this implementation post-shift O₂ capture has essentially no competing chemical loss, so doubling total capture changes the short-lived allyl concentration with little effect on stable products.

The [branching and HPALD figure](../results/study/plots/lim2_yields.pdf) compares the response to changing the capture site with the response to changing product selectivity at a fixed site. Moving Case I α from 85% to 95% reduces the γ fraction from 15% to 5%. The Case I HPCE concentration drops by about two thirds, while the mean OH changes by just −0.190%. Reducing the fraction of α capture forming HPALD from 100% to 90% in Case I lowers mean OH by 1.92%. The missing 10% goes to the unassigned tracer, so this test assumes no subsequent radical production from that fraction.

For the centered ±1% and ±0.01 tests, `response_pct = 50 (high_mean − low_mean) / baseline_mean`. Other rows use `100 (trial_mean − baseline_mean) / baseline_mean`, with the baseline stored in the low column. A zero denominator leaves the response blank. The perturbations include compensating γ changes, the two capture coefficients, Z/β equilibrium ratios, HPALD production and destruction, γ5 alternatives, di-HPCARP, grouped product reactions and HCHO wall-source scenarios. They are local and one-at-a-time contrasts. The chamber and all other parameters remain fixed within each chemical contrast.

## Which fraction of primary peroxy loss goes through H shifts?

The [loss budget](../results/reports/peroxy_fates.csv) sums chemically irreversible losses of the six terminal E, β and Z species plus ISOP34O2. Counts include 1,6-H and 1,5-H shifts and reactions with NO, HO₂, NO₃ and the organic peroxy pool. Reversible O₂ exchange, dilution and secondary peroxy chemistry are excluded. The rates are integrated as equivalent ppbv from 08:35:30 to 14:59:30. The minute-grid 1,6-H integral agrees with the independent solver counter within 0.029% for all nonzero cases.

The combined H-shift fractions are 30.69% for Novelli MCM, 33.17% for M1, 51.64% for M2, 50.96% for M3, 45.71% for LIM1, 48.69% for LIM2-RCC and 50.12% for LIM2-UCC. For UCC, 45.89 percentage points come from 1,6-H and 4.23 from 1,5-H. Restricting the pool to the six terminal species gives 51.31%. This recovers the approximate half-loss regime described by [Novelli et al.](https://acp.copernicus.org/articles/20/3333/2020/) under a specific weighting. OH regeneration below uses a different budget.

[![Peroxy H-shift fractions and OH mean ratios](../report/figures/overview.png)](../report/figures/overview.pdf)

## OH regeneration and the common primary source

[The regeneration calculation](../results/reports/oh_regeneration.csv) applies Eq. 2 of [Novelli et al. (2020)](https://acp.copernicus.org/articles/20/3333/2020/) to coincident illuminated rows with positive OH and reactivity. For each row the estimate is `1 − primary OH production / (kOH × [OH])`. The primary source is calculated from O₃ photolysis with the water-dependent O(¹D) yield plus HONO photolysis. Replacing the denominator with paired measurements yields a proxy. The numerator still uses assumed HONO and its estimated photolysis frequency.

The main 20 July analysis includes 119 such observations. Median regeneration is 0.867 with measured loss and 0.845 with LIM2 loss. These values substantially exceed the roughly 0.5 discussed by Novelli for low NO. The sample selection, primary source and aggregation matter. Increasing the assumed HONO by a factor of two lowers the medians to 0.800 and 0.796 respectively. The closeness of two estimates sharing a numerator provides little independent evidence for a particular primary source. The CSV preserves the quartiles and the alternative pooled estimate `1 − ΣP / ΣL`. No clipping is applied to individual values.

## Bulk-rate comparison and limitations

The paper's [Table 2](https://acp.copernicus.org/articles/20/3333/2020/) gives rounded phenomenological bulk rates. Kiste instead calculates explicit transient concentrations and, independently, steady-state isomer fractions. The table shows the effects of the weighting and temperature choices in s⁻¹.

| Model | Paper | Sum of fluxes / sum of pools | Mean steady-state rate | Mean steady-state rate at 298 K |
|---|---:|---:|---:|---:|
| Novelli MCM | 0.002 | 0.01256 | 0.01683 | 0.00621 |
| M1 | 0.002 | 0.01459 | 0.02485 | 0.00856 |
| M2 | 0.006 | 0.03738 | 0.04480 | 0.01327 |
| M3 | 0.006 | 0.03748 | 0.04483 | 0.01334 |
| LIM1 | 0.008 | 0.02842 | 0.03110 | 0.01152 |
| LIM2-RCC | — | 0.03321 | 0.04764 | 0.01465 |
| LIM2-UCC | — | 0.03554 | 0.05813 | 0.01656 |

The published numbers are **not reproduced** by the definitions in [the chemistry notes](chemistry.md). The measured temperatures average 312.97 K, and the 298 K comparison still differs. The combination of bath concentrations, choice of peroxy denominator and source weighting matters. No rate was tuned to force that agreement. A direct replication of the publication would require the original chamber calibration and the precise population averaging used by the authors.

An independent check fixes the competing loss rate ktr for all primary peroxy isomers. The stationary LIM1 solution, with the original Peeters OH branching weights, differs from the [published analytical expressions](chemistry.md#independent-stationary-benchmark) by at most 3.58% on their common grid. At 298 K and ktr = 0.010 s⁻¹, the calculated bulk is 0.00746 s⁻¹ versus 0.00736 s⁻¹ from SB4. A single such example close to 0.008 s⁻¹ does not resolve the Table 2 discrepancy under time-dependent chamber conditions.

![Stationary LIM1 benchmark and comparison of the model families](../results/reports/bulk_rates.png)

Other limitations include the one-point Case I rate anchor with assumed LIM1 temperature dependence, the representation of revised equilibrium by changing only Z redissociation, the use of fixed 300 K capture and γ5 values at higher temperatures, the unmeasured zero-air source terms and the 120 s feed assumption. These assumptions should be tested before using the results as fitted kinetic constraints.

The [three additional controls](../results/assumptions/figures.pdf) quantify the first two issues. Holding the Case I shift constant at 1.198045 s⁻¹ reduces window-mean OH by **11.15%** and Case I HPALD by **44.43%** relative to the main temperature-dependent calculation. Holding the Case II shift at 9.37 s⁻¹ reduces OH by 3.77%. Keeping the York Z/β ratios with the LIM2 shift and capture chemistry raises OH by 20.02%. These are limiting scenarios. For this warm experiment, refining the Case I temperature law and exchange is likely to have more impact on OH than choosing between the V3 γ5 estimates. Run `make controls` to repeat these comparisons.

## Numerical checks

The delivered suite passed `make verify-campaign` across 97 baseline trajectories (including repeated controls) and 115 sensitivity trajectories. With the additional paper runs the totals reach 116 baselines and 230 perturbations. The [factor comparison](lim2_effects.md) separately covers 2,310 trajectories and 300 chamber combinations including repeated endpoints. The [M3 controls](../results/reports/m3_diagnostics.pdf) add 20 trajectories across four schedules, with [420 interval scores](../results/effects/m3_windows.csv). The [Case I comparison](case_i.md) evaluates 56 combinations and replays the eight previous models for direct comparison with M3. The chemical budget calculation replays 22 trajectories for source and loss accounting. Across the baseline time series the maximum absolute difference between cumulative shifts and the sum of product formation and remaining post-shift allyl was 7.22 × 10⁻¹³ ppbv. This tests the channel bookkeeping. It does not test the physical validity of the assumed branching fractions.

* At 280, 300 and 320 K the separately compiled original KPP sources and the selected York kinetics agree on 1,944 reaction fluxes and 610 species derivatives per state. The largest relative discrepancy was below 4 × 10⁻¹⁵ on the reference workstation.
* Tests cover all presets, yield and rate equivalence, 117-member RO₂ conservation, the analytic Jacobian, a separate five-species stationary balance, dose overlap, dilution and measurement mapping. Debug tests include Fortran bounds and floating-point checks.
* Reducing the maximum forcing interval from 60 s to 2 s changed each of the seven matched mean ratios by less than 0.03% relative. The RMS difference in the OH trace relative to mean OH was 1.60% at 60 s and 0.21% at 10 s against that reference. The supplied configuration uses 10 s. At this spacing the [maximum relative change in the ratios](../results/convergence.csv) is 0.0032% against 2 s. A separate solver-tolerance check tightened both tolerances by a factor of 100 at fixed 60 s forcing and changed each mean ratio by less than 0.00001% relative.
* The original MCM example reproduces the supplied `mixrat.dat` and `jval.dat` byte for byte. A standalone replay of M2 using just the saved namelists, event file and forcing file reproduced the reference coefficients and time series byte for byte.
