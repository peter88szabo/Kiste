# Kiste plot gallery

**[Scientific report · 66 pages](../report/kiste.pdf)** · [Six main findings](../report/kiste.pdf#page=65) · [Offline comparison](../report/lim2-explorer.html) · [Editable LaTeX ZIP](../report/kiste-latex.zip) · [Page guide](../report/README.md)

[Chamber comparison · 15 pages](../results/reports/chamber.pdf) · [Sensitivity analysis · 21 pages](../results/reports/sensitivity.pdf) · [All 46 low-NO figures](../results/study/figures.pdf)

The main comparison uses the 20 July 2016 SAPHIR experiment in [Novelli et al. (2020)](https://acp.copernicus.org/articles/20/3333/2020/). The points show measurements. Vertical lines mark injection starts. Open a PNG for a quick view or a PDF for the vector figure.

## Comparing the Case I inputs

[Earlier pair, updated LIM2, M3 and measurements](../results/reports/case_i_chamber.pdf) · [Direct M3 distances](../results/effects/case_i_m3.csv) · [Source check and discussion](case_i.md)

[![Case I conversion, OH error and summed product error under both dose assumptions](../report/figures/case_i.png)](../report/figures/case_i.pdf)

| 20 July trajectories | Inferred feeds | Logged feeds |
|:--|:--|:--|
| LIM2-UCC | [PDF](../results/reports/case_i_ucc_study.pdf) · [PNG](../results/reports/case_i_ucc_study.png) | [PDF](../results/reports/case_i_ucc_logged.pdf) · [PNG](../results/reports/case_i_ucc_logged.png) |
| LIM2-RCC | [PDF](../results/reports/case_i_rcc_study.pdf) · [PNG](../results/reports/case_i_rcc_study.png) | [PDF](../results/reports/case_i_rcc_logged.pdf) · [PNG](../results/reports/case_i_rcc_logged.png) |

[![Current minus earlier error for each isoprene addition](../report/figures/case_i_windows.png)](../report/figures/case_i_windows.pdf)

[Changes after each feed](../results/effects/case_i_windows.csv) · [Why the third feed matters](case_i.md#which-feed-accounts-for-the-change) · [Case I analysis on pages 27–29](../report/kiste.pdf#page=27)

## Why the variants differ

[Read the comparison](lim2_effects.md) · [Kinetic inputs](chemistry.md) · [Response tables](../results/effects/effects.csv)

[![NMAE differences for LIM2-UCC and LIM2-RCC against ten references](../report/figures/model_differences.png)](../report/figures/model_differences.pdf)

| Question | Vector PDF | PNG |
|:--|:--|:--|
| How do both LIM2 variants track M3, LIM1 and the instruments? | [Trajectories](../results/study/plots/lim2_comparison.pdf) | [Preview](../results/study/plots/lim2_comparison.png) |
| What does the Case II shift alone do on five reference mechanisms? | [Rate-only changes](../report/figures/case2_shift.pdf) | [Preview](../report/figures/case2_shift.png) |
| What if M3 keeps its own products and uses the UCC Case II pair? | [UCC on M3](../results/reports/m3_case2_ucc.pdf) | [Preview](../results/reports/m3_case2_ucc.png) |
| What if M3 uses the RCC pair? | [RCC on M3](../results/reports/m3_case2_rcc.pdf) | [Preview](../results/reports/m3_case2_rcc.png) |
| Which errors are smaller under the inferred low-NO feeds? | [Paired differences](../report/figures/model_differences.pdf) | [Preview](../report/figures/model_differences.png) |
| What supplies the first-generation reactive Z isomer? | [Isomer populations and fluxes](../report/figures/isomer_supply.pdf) | [Preview](../report/figures/isomer_supply.png) |
| How do rates, equilibrium, other exchange and α/γ partition change the fit? | [Chemical contributions](../report/figures/contributions.pdf) | [Preview](../report/figures/contributions.png) |
| Where does OH come from and which compounds change the GC signal? | [Reaction budgets](../report/figures/channel_budget.pdf) | [Preview](../report/figures/channel_budget.png) |
| How does the ranking change with the doses and effective HONO? | [Chamber input grid](../report/figures/chamber_grid.pdf) | [Preview](../report/figures/chamber_grid.png) |

## Additional figures in the scientific report

| Figure | Vector PDF | PNG |
|:--|:--|:--|
| Share of peroxy loss through H shifts and agreement with OH | [Page 1](../report/figures/overview.pdf) | [Preview](../report/figures/overview.png) |
| Ratios of paired means on 18, 19 and 20 July at nominal doses | [Page 16](../report/figures/transfer.pdf) | [Preview](../report/figures/transfer.png) |
| Gross HPALD, di-HPCARP and HPCE formation per case and interval | [Page 20](../report/figures/gross_products.pdf) | [Preview](../report/figures/gross_products.png) |
| How dose assumptions affect the sensitivity of measurement errors | [Page 31](../report/figures/tradeoffs.pdf) | [Preview](../report/figures/tradeoffs.png) |

[![Paired sensitivity results for nominal and inferred isoprene amounts](../report/figures/tradeoffs.png)](../report/figures/tradeoffs.pdf)

## Chamber comparison

[![Observed radicals, reactivity, isoprene, products and CO compared with M2, M3, LIM1 and LIM2](../results/study/plots/leuven.png)](../results/study/plots/leuven.pdf)

| Experiment or control | PDF figures |
|:--|:--|
| 18 July · nominal doses | [Open figures](../results/day18/figures.pdf) |
| 19 July · nominal doses | [Open figures](../results/day19/figures.pdf) |
| 20 July · nominal doses | [Open figures](../results/logged/figures.pdf) |
| 20 July · inferred doses, low NO | [Open figures](../results/study/figures.pdf) |
| M2, M3, LIM1, LIM2-UCC and LIM2-RCC | [Open figures](../results/leuven/figures.pdf) |
| Instantaneous Tier-2 pulses | [Open figures](../results/tier2/figures.pdf) |
| Constant shift rates and native exchange | [Open figures](../results/assumptions/figures.pdf) |
| Standalone injection example | [Open figures](../results/example/run/figures.pdf) |

## Sensitivity by isomer

The two 1,6-H trials double one intrinsic rate at a time. Case I starts with OH addition to C1. Case II starts with OH addition to C4. See [the sensitivity analysis](sensitivity.md) for the calculation and its limitations.

[![LIM2 changes after doubling the 1,6-H rate separately for Case I and Case II](../results/study/plots/lim2_hshift_traces.png)](../results/study/plots/lim2_hshift_traces.pdf)

| Test | LIM1 | LIM2-UCC | LIM2-RCC |
|:--|:--|:--|:--|
| Time evolution after doubling the shift rate | [PNG](../results/study/plots/lim1_hshift_traces.png) · [PDF](../results/study/plots/lim1_hshift_traces.pdf) | [PNG](../results/study/plots/lim2_hshift_traces.png) · [PDF](../results/study/plots/lim2_hshift_traces.pdf) | [PNG](../results/study/plots/lim2_rcc_hshift_traces.png) · [PDF](../results/study/plots/lim2_rcc_hshift_traces.pdf) |
| Local 1,6-H response | [PNG](../results/study/plots/lim1_hshift.png) · [PDF](../results/study/plots/lim1_hshift.pdf) | [PNG](../results/study/plots/lim2_hshift.png) · [PDF](../results/study/plots/lim2_hshift.pdf) | [PNG](../results/study/plots/lim2_rcc_hshift.png) · [PDF](../results/study/plots/lim2_rcc_hshift.pdf) |
| Local α response | [PNG](../results/study/plots/lim1_branching.png) · [PDF](../results/study/plots/lim1_branching.pdf) | [PNG](../results/study/plots/lim2_branching.png) · [PDF](../results/study/plots/lim2_branching.pdf) | [PNG](../results/study/plots/lim2_rcc_branching.png) · [PDF](../results/study/plots/lim2_rcc_branching.pdf) |
| Centered perturbations | [PNG](../results/study/plots/lim1_local.png) · [PDF](../results/study/plots/lim1_local.pdf) | [PNG](../results/study/plots/lim2_local.png) · [PDF](../results/study/plots/lim2_local.pdf) | [PNG](../results/study/plots/lim2_rcc_local.png) · [PDF](../results/study/plots/lim2_rcc_local.pdf) |
| Doubled reaction rates | [PNG](../results/study/plots/lim1_doubling.png) · [PDF](../results/study/plots/lim1_doubling.pdf) | [PNG](../results/study/plots/lim2_doubling.png) · [PDF](../results/study/plots/lim2_doubling.pdf) | [PNG](../results/study/plots/lim2_rcc_doubling.png) · [PDF](../results/study/plots/lim2_rcc_doubling.pdf) |
| Branching and HPALD selectivity | [PNG](../results/study/plots/lim1_yields.png) · [PDF](../results/study/plots/lim1_yields.pdf) | [PNG](../results/study/plots/lim2_yields.png) · [PDF](../results/study/plots/lim2_yields.pdf) | [PNG](../results/study/plots/lim2_rcc_yields.png) · [PDF](../results/study/plots/lim2_rcc_yields.pdf) |
| γ5 yield within γ | No γ5 channel | [PNG](../results/study/plots/lim2_gamma5.png) · [PDF](../results/study/plots/lim2_gamma5.pdf) | [PNG](../results/study/plots/lim2_rcc_gamma5.png) · [PDF](../results/study/plots/lim2_rcc_gamma5.pdf) |
| Later oxidation products | [PNG](../results/study/plots/lim1_product_sensitivity.png) · [PDF](../results/study/plots/lim1_product_sensitivity.pdf) | [PNG](../results/study/plots/lim2_product_sensitivity.png) · [PDF](../results/study/plots/lim2_product_sensitivity.pdf) | [PNG](../results/study/plots/lim2_rcc_product_sensitivity.png) · [PDF](../results/study/plots/lim2_rcc_product_sensitivity.pdf) |
| Formaldehyde wall source | [PNG](../results/study/plots/lim1_wall.png) · [PDF](../results/study/plots/lim1_wall.pdf) | [PNG](../results/study/plots/lim2_wall.png) · [PDF](../results/study/plots/lim2_wall.pdf) | [PNG](../results/study/plots/lim2_rcc_wall.png) · [PDF](../results/study/plots/lim2_rcc_wall.pdf) |
| Change in measured error | [PNG](../results/study/plots/lim1_fit.png) · [PDF](../results/study/plots/lim1_fit.pdf) | [PNG](../results/study/plots/lim2_fit.png) · [PDF](../results/study/plots/lim2_fit.pdf) | [PNG](../results/study/plots/lim2_rcc_fit.png) · [PDF](../results/study/plots/lim2_rcc_fit.pdf) |

## Other low-NO figures

| Comparison | Figure |
|:--|:--|
| LIM1, LIM2, M2 and M3 | [PNG](../results/study/plots/leuven.png) · [PDF](../results/study/plots/leuven.pdf) |
| MCM and Novelli variants | [PNG](../results/study/plots/kinetics.png) · [PDF](../results/study/plots/kinetics.pdf) |
| Branching schemes | [PNG](../results/study/plots/branching.png) · [PDF](../results/study/plots/branching.pdf) |
| Additional mechanisms | [PNG](../results/study/plots/controls_1.png) · [PDF](../results/study/plots/controls_1.pdf) |
| Full day and experimental window | [PNG](../results/study/plots/full_day.png) · [PDF](../results/study/plots/full_day.pdf) |
| Mean bias by instrument | [PNG](../results/study/plots/bias.png) · [PDF](../results/study/plots/bias.pdf) |
| Bias by injection interval | [PNG](../results/study/plots/injections.png) · [PDF](../results/study/plots/injections.pdf) |
| Case-resolved products · group 1 | [PNG](../results/study/plots/products.png) · [PDF](../results/study/plots/products.pdf) |
| Case-resolved products · group 2 | [PNG](../results/study/plots/products_group_2.png) · [PDF](../results/study/plots/products_group_2.pdf) |
| Case-resolved products · group 3 | [PNG](../results/study/plots/products_group_3.png) · [PDF](../results/study/plots/products_group_3.pdf) |
| Rates and fluxes · group 1 | [PNG](../results/study/plots/rates.png) · [PDF](../results/study/plots/rates.pdf) |
| Rates and fluxes · group 2 | [PNG](../results/study/plots/rates_group_2.png) · [PDF](../results/study/plots/rates_group_2.pdf) |
| Rates and fluxes · group 3 | [PNG](../results/study/plots/rates_group_3.png) · [PDF](../results/study/plots/rates_group_3.pdf) |
| Selected species · group 1 | [PNG](../results/study/plots/species_1.png) · [PDF](../results/study/plots/species_1.pdf) |
| Selected species · group 2 | [PNG](../results/study/plots/species_1_group_2.png) · [PDF](../results/study/plots/species_1_group_2.pdf) |
| Selected species · group 3 | [PNG](../results/study/plots/species_1_group_3.png) · [PDF](../results/study/plots/species_1_group_3.pdf) |

## Cross-run checks

| Comparison | Figure |
|:--|:--|
| Isoprene amounts and timing | [PNG](../results/reports/delivery.png) · [PDF](../results/reports/delivery.pdf) |
| Reduced Python and detailed Fortran mechanisms | [PNG](../results/reports/python.png) · [PDF](../results/reports/python.pdf) |
| HONO and feed duration | [PNG](../results/reports/forcing_sensitivity.png) · [PDF](../results/reports/forcing_sensitivity.pdf) |
| Shift rate and Z/β equilibrium | [PNG](../results/reports/shift_exchange.png) · [PDF](../results/reports/shift_exchange.pdf) |
| Steady-state benchmark against LIM1 SI | [PNG](../results/reports/bulk_rates.png) · [PDF](../results/reports/bulk_rates.pdf) |

[All instrument scores](../results/reports/all_scores.csv) · [Injection intervals](../results/study/injection_scores.csv) · [Sensitivity scores](../results/study/sensitivity_scores.csv) · [How to reproduce these runs](../readm.md)

To keep this reference set intact, run `make campaign OUT=results/repeat`. For the complete calculations, follow with `make paper-runs OUT=results/repeat` and `make effects OUT=results/repeat`. Open `results/repeat/README.md` for the new run index and offline HTML reports.
