# Why do LIM2-UCC and LIM2-RCC perform differently?

[Scientific report, pp. 35–58](../report/kiste.pdf#page=35) · [Plots](plots.md) · [Rate sources and equations](chemistry.md) · [How to run a model](../readm.md) · [Download the interactive comparison](../report/lim2-explorer.html)

**The strongest evidence is for a change in the supply and consumption of the first-generation Z-δ peroxy isomers.** LIM2-UCC reduces all seven errors relative to LIM1, M1 and the rounded Caltech comparison on 20 July with the inferred additions. M2 and M3 already supply much more of the reactive Case I isomer than M1. Relative to these two mechanisms, the faster LIM2 1,6-H shifts and the smaller equilibrium Z/β ratios pull in opposite directions. RCC improves six signals over LIM1 and has a slightly higher ΔCO error. The HPALD yield helps explain the remaining HO₂* and CO differences. M3 has the smaller error for six of the seven signals under these inputs.

[![Measurements and model trajectories for M3, LIM1, LIM2-RCC and LIM2-UCC](../results/study/plots/lim2_comparison.png)](../results/study/plots/lim2_comparison.pdf)

## 1. What the experiment can distinguish

The primary comparison uses the 20 July 2016 low-NO SAPHIR experiment in [Novelli et al. (2020)](https://acp.copernicus.org/articles/20/3333/2020/), with a mean NO mixing ratio of 126 pptv. All mechanisms receive the same three 120 s feeds and [chamber constraints](chamber.md). The first schedule infers 4.824, 5.192 and 5.536 ppbv isoprene from changes in OH reactivity. The second uses the nominal log amounts of 4.3, 4 and 4 ppbv. Keep the two analyses separate.

The table reports normalized mean absolute error (NMAE) in percent for the **inferred** case. For each instrument, the numerator sums the absolute model–observation differences over available pairs. The denominator sums the absolute observations. Lower is better. For instance, LIM2-UCC reduces OH error by 2.04 percentage points (pp) compared with LIM1. No overall score combines the seven signals.

| Mechanism | OH | HO₂* | RO₂* | OH reactivity | Isoprene | GC sum | ΔCO |
|:--|--:|--:|--:|--:|--:|--:|--:|
| M0 | 64.88 | 40.54 | 37.32 | 27.12 | 101.93 | 76.43 | 65.06 |
| York MCM | 45.02 | 29.14 | 33.67 | 8.66 | 47.20 | 60.25 | 43.25 |
| Novelli MCM | 46.69 | 30.43 | 34.81 | 10.22 | 50.39 | 61.87 | 45.10 |
| M1 | 46.00 | 31.46 | 34.57 | 9.96 | 48.42 | 54.93 | 42.33 |
| Caltech, Tier-2 anchors | 45.65 | 31.29 | 34.46 | 9.74 | 47.59 | 53.59 | 41.84 |
| M2 | 32.78 | 24.03 | 30.44 | 3.25 | **18.45** | 6.11 | **22.64** |
| M3 | **32.52** | **16.76** | **30.20** | **3.09** | 19.67 | **5.36** | 29.12 |
| LIM1 | 35.45 | 24.06 | 31.42 | 3.98 | 26.05 | 19.04 | 29.74 |
| Tier-2 split | 35.87 | 21.67 | 31.32 | 4.51 | 27.78 | 20.60 | 33.02 |
| [LIM2-RCC](../models/lim2-rcc.nml) | 34.03 | 20.56 | 30.79 | 3.55 | 23.26 | 13.20 | 29.84 |
| [LIM2-UCC](../models/lim2-ucc.nml) | 33.41 | 20.07 | 30.56 | 3.31 | 21.60 | 10.14 | 28.56 |

The asterisks indicate simulated instrument responses. The gas chromatograph (GC) constrains **MVK + MACR + ISOPOOH** at just 12 times. HPALD and the γ5 epoxide HPCE are outside this sum. The experiment cannot assign a product error to an individual carbonyl or measure an epoxide yield from these data. NMAE also differs from bias. At 314 paired OH samples the observed mean was 5.870 × 10⁶ molecules cm⁻³, compared with 4.375 for LIM1, 4.545 for RCC, 4.632 for UCC and 4.775 for M3 in the same units. UCC still underpredicts mean OH by 21.1%.

[![Differences in NMAE relative to each earlier model](../report/figures/model_differences.png)](../report/figures/model_differences.pdf)

### Was the previous LIM2 closer?

[Compare the Case I controls](case_i.md#changes-against-saphir-and-m3) · [Earlier and current time series against SAPHIR and M3](../results/reports/case_i_chamber.pdf)

The earlier Case I pair, 0.77 s⁻¹ and K = 0.008344 at 298 K, gives lower UCC and RCC errors on all seven signals with inferred doses. The UCC difference is modest for OH (33.05% earlier, 33.41% updated) and larger for the GC sum (8.15% earlier, 10.14% updated). At the old equilibrium, changing only the rate improves OH error to 30.77%. The lower equilibrium ratio depletes Z and offsets the effect of this faster shift. In the complete update, the Case I integrated shift decreases by 4.31%. For nominal 20 July doses the GC comparison reverses, from 19.01% earlier to 17.13% updated. The temperature dependence of K is assumed outside 298 K.

## 2. Follow the reactive isomers

OH addition at C1 leads to Case I and addition at C4 to Case II. The first 1,6-H shift consumes the **Z-δ-OH peroxy radical** in each family. Its rate coefficient `k16` in s⁻¹ is distinct from the O₂ capture coefficient of the allyl radical formed *after* the shift. Both LIM2 versions use the [seven-path Case I Eckart estimate](case_i.md) of **1.198045 s⁻¹** and the provisional **K = 0.005** at 298 K. The Case II UCC value of **9.37 s⁻¹** and the RCC alternative of **6.12 s⁻¹** come from the corrected six-path sums. The [temperature table and workbook cells](chemistry.md#first-generation-z-δ-oh-peroxy-data) document the calculation. The chamber was warmer, 308.59–318.52 K. The arithmetic mean Case II rates are 22.33 and 14.44 s⁻¹ in UCC and RCC. Case I averages 2.83 s⁻¹ with the assumed LIM1 temperature dependence. The new references are 298 K inputs to those temperature curves.

For one family the integrated shift flux is ∫ k₁₆[Z] dt. Three questions explain most of its variation.

1. How much β peroxy is available?
2. What [Z] would reversible O₂ exchange supply at equilibrium, K(T)[β]?
3. How closely does the actual [Z] follow that supply while the shift and competing sinks consume it?

The table uses **β-weighted** K = ∫ K[β] dt / ∫ [β] dt and a supply ratio ∫ [Z] dt / ∫ K[β] dt. A ratio near one indicates that the Z population tracks the equilibrium estimate on average. These time integrals use the 385 one-minute samples from 08:35:30 to 14:59:30 UTC. The final two columns independently use the solver counters from the first feed at 08:32 through 14:59:30. This extra 210 s explains the small difference from integrals of the sampled flux in [isomer_exposure.csv](../results/reports/isomer_exposure.csv).

| Model | K I × 10³ | K II × 10³ | Z supply I | Z supply II | Shift I, ppbv | Shift II, ppbv |
|:--|--:|--:|--:|--:|--:|--:|
| M1 | 2.28 | 11.80 | 99.5% | 87.5% | 0.629 | 2.811 |
| M2 | 16.66 | 18.84 | 99.1% | 72.7% | 3.101 | 3.196 |
| M3 | 16.66 | 18.84 | 99.2% | 72.8% | 3.046 | 3.165 |
| LIM1 | 17.19 | 18.90 | 97.5% | 24.3% | 2.692 | 2.672 |
| LIM2-RCC | 6.47 | 11.88 | 99.8% | 65.8% | 2.480 | 3.368 |
| LIM2-UCC | 6.47 | 11.70 | 99.8% | 55.0% | 2.480 | 3.596 |

[![Equilibrium supply, Z depletion and the integrated 1,6-H flux](../report/figures/isomer_supply.png)](../report/figures/isomer_supply.pdf)

* **LIM1 → LIM2.** LIM1 has a high equilibrium Z/β ratio but a depleted Case II Z population. Restoring faster O₂ exchange replenishes Z. Together with the faster shift this adds 0.924 ppbv of Case II flux for UCC, while Case I falls by 0.212 ppbv. Dividing the LIM2 exchange rates in both directions by five at fixed K removes 0.92 ppbv of Case II flux and raises OH error by 2.94 pp. K alone cannot explain this change.
* **M1 and Caltech → LIM2.** M1 uses the published S3 temperature expressions. The separate Caltech file uses rounded Tier-2 anchors. In M1, Case I tracks its equilibrium estimate closely, but that estimate is very low. A larger K increases Z supply. Together with the faster intrinsic shift it raises Case I shift flux by a factor of 3.94. Averaged across the possible replacement orders, the new shifts and K each account for several points of OH improvement. M1 and M2 use the same intrinsic shifts and 40% HPALD fraction. Their large separation provides an independent test of the exchange explanation.
* **M2 and M3 → LIM2.** Both already use York exchange. M3 and UCC shift 6.212 and 6.077 ppbv, respectively. UCC converts 0.566 ppbv less in Case I and 0.431 ppbv more in Case II. Similar totals conceal different HPALD and di-HPCARP production. M3 gives 75% HPALD in both families, M2 gives 40%, and UCC gives 85% and 50%.
* **York MCM and Novelli MCM → LIM2.** Each starts near 3.06 ppbv of total shift flux. Faster intrinsic shifts are the dominant improvement. The York comparison also separates the Novelli changes to photochemistry and di-HPCARP chemistry. Against the earlier Tier-2 split, the product fractions already match, so the improvement comes primarily from first-generation kinetics.
* **M0** removes the exchange network and additional 1,5-H routes. It cannot serve as a clean 1,6-H knockout. Restoring the exchange graph with both 1,6-H shifts still suppressed (`no16_york`) gives 60.97% OH error. Turning off only the two shifts on UCC increases its OH error by 27.61 pp. The corresponding individual increases are 11.70 pp for Case I and 13.76 pp for Case II. The difference between the combined and individual changes measures interaction.

In the [seven-species loss budget](../results/reports/peroxy_fates.csv), the combined 1,6- and 1,5-H routes account for 45.71% of primary loss in LIM1, 48.69% in RCC, 50.12% in UCC, 51.64% in M2 and 50.96% in M3. The 1,6-H route alone accounts for 40.73% in LIM1 and 45.89% in UCC. The denominator excludes redissociation and dilution. This fraction and the gross flux answer different questions.

## 3. Change one chemical assumption at a time

All replacements are evaluated on a common reaction network. First introduce explicit allyl + O₂ capture with the old **net** HPALD fractions, zero epoxide and the remainder as di-HPCARP. This mapping permits a fair kinetic comparison. It does not imply that the earlier studies measured α capture. The [capture-only difference](../results/effects/effects.csv) is kept separately. For LIM1 it changes OH error by about +0.000004 pp.

The [comparison generator](../tools/effect_design.py) then replaces the following groups in every possible order.

| Group | Change to reach LIM2 | What stays fixed during this change |
|:--|:--|:--|
| `shift` | Intrinsic k₁₆(T) in Cases I and II | Exchange, K and conditional yields |
| `equilibrium` | Z/β ratio K(T) through the reverse Z coefficient | Remaining exchange rates and k₁₆(T) |
| `exchange` | Other O₂ addition and redissociation rates, including E/β exchange | Selected K(T) and shift rates |
| `partition` | α/γ capture fractions, and hence net HPALD with the default selectivities | Total capture rate and conditional γ5 |
| `epoxide` | HPCE yield within the γ branch, balanced by di-HPCARP | α/γ fractions and HPALD |
| `background` | Novelli photolysis and di-HPCARP changes for the York control | First-generation kinetics and product fractions |

Each row below averages the marginal change from a group across all replacement orders (Shapley allocation). For paired groups the two within-group orders, I then II and II then I, share the effect between cases. Each pair adds to its group, and the groups plus the initial capture step add to the total before rounding. Dashes mean the group already matches. These are differences between defined calculations. The grouping and the way K is imposed influence the allocation.

### Contributions to OH error, pp

| Reference → target | k₁₆ | K | Other exchange | α/γ | γ5 | Background | Total |
|:--|--:|--:|--:|--:|--:|--:|--:|
| York MCM → UCC | −17.00 | +4.10 | — | −0.07 | −0.003 | +1.35 | −11.61 |
| Novelli MCM → UCC | −17.67 | +4.36 | — | +0.03 | −0.003 | — | −13.28 |
| M1 → UCC | −6.73 | −5.31 | −0.08 | −0.47 | −0.005 | — | −12.59 |
| Caltech → UCC | −6.20 | −5.47 | −0.09 | −0.47 | −0.005 | — | −12.24 |
| M2 → UCC | −5.48 | +6.12 | — | 0.00 | −0.008 | — | +0.63 |
| M3 → UCC | −5.08 | +5.55 | — | +0.42 | −0.006 | — | +0.88 |
| LIM1 → UCC | −5.33 | +5.90 | −2.71 | +0.10 | −0.007 | — | −2.04 |
| Tier-2 split → UCC | −5.39 | +5.61 | −2.68 | — | −0.007 | — | −2.46 |
| York MCM → RCC | −16.71 | +4.37 | — | −0.08 | −0.003 | +1.42 | −10.99 |
| Novelli MCM → RCC | −17.28 | +4.60 | — | +0.02 | −0.003 | — | −12.66 |
| M1 → RCC | −5.81 | −5.51 | −0.15 | −0.50 | −0.005 | — | −11.97 |
| Caltech → RCC | −5.29 | −5.67 | −0.16 | −0.50 | −0.005 | — | −11.62 |
| M2 → RCC | −5.10 | +6.38 | — | −0.02 | −0.009 | — | +1.25 |
| M3 → RCC | −4.71 | +5.78 | — | +0.44 | −0.006 | — | +1.50 |
| LIM1 → RCC | −4.99 | +6.12 | −2.64 | +0.09 | −0.007 | — | −1.42 |
| Tier-2 split → RCC | −5.04 | +5.81 | −2.60 | — | −0.007 | — | −1.84 |

Against M1, **Case I** contributes −5.30 of the −5.31 pp effect of the revised K. Faster shifts contribute −6.73 pp, with similar contributions from the two families. Relative to LIM1, the Case I and II shift contributions are −4.750 and −0.583 pp, respectively. Their K contributions are +5.467 and +0.438 pp. Other exchange rates contribute −2.71 pp to OH error and add 0.907 ppbv of Case II flux on average. These results explain how the revised equilibrium can offset the effect of a faster shift while LIM2-UCC still improves on LIM1.

[![Order-averaged changes in model errors for each group](../report/figures/contributions.png)](../report/figures/contributions.pdf)

For the GC sum, k₁₆, K and other exchange contribute −12.00, +11.08 and −7.79 pp against LIM1. Against M3 they contribute −4.23, +8.44 and 0 pp. The product partition adds +0.57 pp to the M3 comparison. The starting equilibrium changes the sign of the rate effect. With all other groups already set to UCC, replacing the M3 shifts at the old K raises GC error from 6.00% to 26.25%. At the new K the same switch reduces error from 39.60% to 10.14%. The [double difference](../results/effects/interactions.csv) is −49.70 pp. The corresponding change in mean GC concentration is only −0.012 ppbv. Absolute errors change slope when predictions cross the observations, which amplifies this interaction in the score.

### How much does 9.37 change the result?

The two mixed rows below exchange only the Case II rate or equilibrium curve, leaving the rest of LIM2 unchanged. Each row uses the full temperature dependence. The first and last rows are the paired models intended for use.

| k₁₆(T) | K(T) | Mean OH, 10⁶ cm⁻³ | Case II shifts, ppbv | OH NMAE | HO₂* NMAE | GC NMAE | ΔCO NMAE |
|:--|:--|--:|--:|--:|--:|--:|--:|
| RCC | RCC | 4.545 | 3.368 | 34.028 | 20.563 | 13.195 | 29.845 |
| UCC | RCC | 4.635 | 3.603 | 33.391 | 20.055 | 10.062 | 28.523 |
| RCC | UCC | 4.541 | 3.358 | 34.055 | 20.583 | 13.322 | 29.897 |
| UCC | UCC | 4.632 | 3.596 | 33.408 | 20.070 | 10.143 | 28.561 |

The rate curve alone lowers OH error by 0.637 pp and GC error by 3.133 pp. K alone raises those errors by 0.027 and 0.127 pp. The paired change lowers them by 0.620 and 3.052 pp. A roughly 55% larger intrinsic rate at chamber temperatures produces only 6.8% more Case II shift flux. Faster consumption reduces the available Z population. Use the paired UCC curve as the preferred electronic structure estimate. The slightly smaller error of one crossed calculation is insufficient grounds for mixing methods.

### Why adding the Case II pair to M3 helps more than the full update

[Direct Case II comparison, both variants](../results/reports/m3_diagnostics.pdf) · [UCC input](../models/m3_case2_ucc.nml) · [RCC input](../models/m3_case2_rcc.nml) · [Three-day scores](../results/effects/m3_direct.csv) · [Errors by injection](../results/effects/m3_windows.csv)

Start with M3. Keep the original Case I chemistry, the direct products and 75% HPALD in both families. Replace only the Case II 1,6-H rate **and** the corresponding Z/β equilibrium. Both the RCC and UCC replacements improve all seven errors with the inferred 20 July doses. The full LIM2 models also change Case I and the product split, which changes that conclusion.

[![Case II shifts in isolation on LIM1, M1, Caltech, M2 and M3](../report/figures/case2_shift.png)](../report/figures/case2_shift.pdf)

The table follows one sequence of changes from M3 to UCC. Values are absolute NMAE in percent. The two Case II pair controls use the direct M3 product scheme. The rate-only and later intermediate runs use explicit capture. Introducing capture alone makes no visible difference to M3 at this precision. The last four rows continue from the preceding UCC step, and the RCC row is an independent comparison.

| Inputs | OH | HO₂* | RO₂* | OH reactivity | Isoprene | GC sum | ΔCO |
|:--|--:|--:|--:|--:|--:|--:|--:|
| M3 | 32.52 | 16.76 | 30.20 | 3.09 | 19.67 | 5.36 | 29.12 |
| M3 + RCC Case II pair | 32.07 | 16.15 | 30.01 | 3.01 | 18.49 | 4.36 | 28.14 |
| M3 + UCC Case II rate only | 31.20 | 14.93 | 29.59 | 2.96 | 16.40 | 6.19 | 26.18 |
| M3 + UCC Case II pair | 31.57 | 15.47 | 29.78 | 2.96 | 17.19 | 5.11 | 27.04 |
| Add Case I rate | 29.44 | 11.61 | 28.51 | 4.00 | 13.88 | 24.32 | 20.29 |
| Add Case I equilibrium | 32.97 | 17.31 | 30.36 | 3.13 | 21.10 | 9.37 | 30.03 |
| Add α/γ split | 33.42 | 20.04 | 30.47 | 3.37 | 21.60 | 10.16 | 28.20 |
| Add γ5, full LIM2-UCC | 33.41 | 20.07 | 30.56 | 3.31 | 21.60 | 10.14 | 28.56 |

The UCC pair raises M3 Case II shift flux from 3.165 to 3.606 ppbv, an increase of 13.9%. With the old yields it forms 4.987 ppbv HPALD. The full UCC calculation forms 3.906 ppbv despite almost the same Case II flux. In the sequence above, adding the Case I equilibrium reduces Case I shift flux from 4.223 to 2.465 ppbv and raises OH error by 3.53 pp. The revised capture split raises HO₂* error by 2.74 pp and improves CO error by 1.83 pp. The order-averaged contributions above allow for other sequences.

[![M3, M3 with only the UCC Case II pair, and LIM2-UCC against the chamber data](../results/reports/m3_case2_ucc.png)](../results/reports/m3_case2_ucc.pdf)

**What holds across the four schedules?** Both Case II controls lower M3 errors for OH, HO₂* and ΔCO on all three nominal days and the inferred 20 July schedule. The other signals give mixed results. The table shows UCC pair minus original M3 in percentage points.

| July schedule | OH | HO₂* | RO₂* | OH reactivity | Isoprene | GC sum | ΔCO |
|:--|--:|--:|--:|--:|--:|--:|--:|
| 18 nominal | −1.59 | −1.62 | +0.68 | +0.69 | +0.37 | −0.05 | −2.59 |
| 19 nominal | −1.61 | −1.04 | +0.19 | −0.49 | −2.84 | −3.92 | −1.99 |
| 20 nominal | −0.34 | −1.08 | −0.33 | +0.62 | +1.88 | +4.58 | −1.67 |
| 20 inferred | −0.95 | −1.30 | −0.42 | −0.13 | −2.48 | −0.25 | −2.08 |

The last row hides an important timing effect. The UCC pair improves M3 OH error in each injection window. For the GC sum, the errors change from 8.10%, 2.60% and 6.30% to 8.80%, 4.02% and 4.11%. Only the third interval improves. There are four samples per interval. With nominal amounts the original model already predicts too little of the GC sum. The same replacement pushes it lower in all three windows. These controls test sensitivity to the Case II pair. They provide no independent support for the older 75% HPALD yield.

To repeat just these comparisons use `make m3-compare OUT=results/work JOBS=2`. For a single day select `--models m3 m3_case2_ucc m3_case2_rcc lim2-ucc lim2-rcc`. In the offline comparison select M3 and then **M3 with Case II shift and K**.

## 4. Separate the second-generation channels

Cases I and II use α/γ capture fractions of 85/15% and 50/50%. With conditional selectivities hα, hγ and eγ the net fractions are

* HPALD = α hα + γ hγ
* HPCE = γ eγ
* di-HPCARP = γ (1 − hγ − eγ)
* Unassigned = α (1 − hα)

The defaults hα = 1 and hγ = 0 make HPALD equal to α. Counting the α change and the resulting HPALD change as two independent improvements would count the same chemistry twice. Three distinct tests address this.

**Replace the capture split.** In the order average going from LIM1 to UCC this produces 0.907 ppbv more HPALD and 0.941 ppbv less di-HPCARP. It reduces HO₂* error by 2.58 pp and raises ΔCO error by 2.67 pp. Relative to M3 it produces 0.543 ppbv less HPALD and 0.550 ppbv more di-HPCARP, raises HO₂* error by 2.39 pp and lowers ΔCO error by 1.43 pp. The HPALD channel forms HO₂, while the di-HPCARP route produces CO. The resulting HO₂ also affects OH through reaction with NO.

**Change HPALD at fixed net HPCE.** Start from UCC and restore just one old net HPALD yield H. Set α = H and eγ = Y(HPCE)/(1 − H). Di-HPCARP balances the probability. The [control rows](../results/effects/controls.csv) are *trial minus final LIM2*. They answer a different question from the order averages.

| Restored fraction | Gross HPALD change, ppbv | OH, pp | HO₂*, pp | GC, pp | ΔCO, pp |
|:--|--:|--:|--:|--:|--:|
| LIM1 I, 50% | −0.852 | −0.182 | +2.450 | −0.052 | −2.665 |
| LIM1 II, 50% | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| M1/M2 I, 40% | −1.098 | −0.224 | +3.165 | −0.059 | −3.416 |
| M1/M2 II, 40% | −0.352 | +0.180 | +1.400 | +0.332 | −1.003 |
| M3 I, 75% | −0.242 | −0.055 | +0.692 | −0.019 | −0.765 |
| M3 II, 75% | +0.876 | −0.378 | −3.391 | −0.748 | +2.613 |

At fixed capture fractions the separate `gamma10_II` trial assigns 10% of γ captures to HPALD, taken from di-HPCARP. It lowers HO₂* error by 0.692 pp and raises CO error by 0.513 pp. The `alpha90` tests leave 10% of α unassigned, making them missing-product tests. The [sensitivity analysis](sensitivity.md) also distinguishes formation yields from photolysis and OH loss.

**Enable γ5 at fixed HPALD.** The V3 text gives **0.02% of γ in I** and **2.5% of γ in II** at 300 K and 760 Torr. These imply 0.003% and 1.25% of total capture. They are held constant in the simulation. UCC yields 0.074 and 44.956 pptv of cumulative HPCE formation, or 99.83% from Case II. Together this is about 0.741% of the total 1,6-H flux. Turning on both branches as the last change gives −0.00997 pp OH and +0.36155 pp ΔCO. A 2 s calculation with tighter tolerances gives −0.01000 and +0.36155 pp. The Case I effect alone is comparable to the numerical variation. The alternative 0.25% reading of the Case I figure remains a [separate model](../models/lim2_fig3.nml).

UCC forms **3.906 ppbv HPALD, 2.125 ppbv di-HPCARP and 0.045 ppbv HPCE** over the three additions. These are accumulated reaction events. Concentrations reflect subsequent chemistry and dilution. HPCE currently has no prescribed follow-up chemistry apart from optional loss. The chamber data cannot validate that assumption.

## 5. Which reactions actually change the measured signals?

[![Selected OH production routes and predicted components of the product signal](../report/figures/channel_budget.png)](../report/figures/channel_budget.pdf)

The [Fortran replay](../src/reaction_budget.f90) evaluates all 1,959 reaction rates at each measured minute. The [accounting script](../tools/reaction_budget.py) checks seven stoichiometric sums against the chemical derivatives. Replaying a trajectory gives a second way to explain the response after the input substitutions above.

**OH.** Let P and L be mean gross chemical production and loss on the OH samples, C the paired mean OH, D = P − L, and λ = L/C. Bars denote midpoints of the two model values. The exact identity ΔC = (ΔP − ΔD − C̄ Δλ)/λ̄ retains transient storage. This λ includes reactions with ISOPOOH and uses the OH sample times. The measured reactivity operator has a different definition.

| UCC minus | HO₂ + NO | OH from shift products | Other sources and storage | Isoprene sink | Other sinks | Δ mean OH |
|:--|--:|--:|--:|--:|--:|--:|
| LIM1 | +0.132 | +0.029 | +0.013 | +0.084 | −0.001 | +0.257 |
| M1 | +0.368 | +0.197 | +0.294 | +0.388 | −0.045 | +1.202 |
| M2 | +0.116 | −0.094 | −0.098 | −0.020 | +0.003 | −0.093 |
| M3 | −0.100 | +0.023 | −0.052 | −0.041 | +0.026 | −0.143 |
| RCC | +0.019 | +0.022 | +0.017 | +0.027 | +0.002 | +0.087 |

All terms are in 10⁶ molecules cm⁻³. Against LIM1 the strongest contributions are more HO₂ + NO recycling and less OH removal by isoprene. Against M3, less recycling accounts for about 70% of the mean OH deficit. These are coupled budget terms. They explain a change in mean concentration, while the switch calculations explain a change in pointwise error.

**GC sum.** From LIM1 to UCC the predicted sum falls from 1.8493 to 1.6980 ppbv. MACR falls by 0.164 ppbv, from 0.4809 to 0.3170. That exceeds the net decrease because MVK rises by 0.015 ppbv. Less Case II β peroxy is available to react with NO (York reaction 429). The feed to the alkoxy radical ISOPDO falls by 0.270 ppbv. Formation of MACR through its decomposition (431) falls by 0.285 ppbv and formation via the competing β 1,5-H shift (1583) by 0.054 ppbv. Gross MACR formation decreases by 0.344 ppbv, partly offset by 0.171 ppbv less chemical loss. The integrated terms are evaluated up to each GC time and then averaged. Against M1, MVK accounts for about 63% of the 0.722 ppbv decrease. The individual components are model predictions.

[OH decomposition](../results/reports/oh_difference.csv) · [Full reaction budget](../results/reports/reaction_budget.csv) · [Channel integrals](../results/reports/channel_budget.csv)

## 6. Does the ranking survive a change of chamber inputs?

[![OH and product error differences across the feed and effective HONO grid](../report/figures/chamber_grid.png)](../report/figures/chamber_grid.pdf)

On the **nominal** 20 July schedule UCC and M3 have OH errors of 30.33% and 30.06%. The product ranking changes. UCC has 17.13% GC error against 21.05% for M3, 14.59% for RCC and 10.67% for LIM1. With nominal amounts on [18, 19 and 20 July](low_no.md#comparing-delivery-schedules-and-experiments), the UCC–M3 OH margins are 0.45, 0.30 and 0.27 pp, respectively. M3 gives smaller OH and HO₂* errors and UCC smaller isoprene, GC and ΔCO errors on each day. With inferred amounts, excluding the first injection interval used for the effective HONO estimate leaves 199 OH pairs. The OH errors are 36.05% for LIM1, 35.26% for RCC, 34.73% for UCC and 33.51% for M3. The later samples still include products of the first injection.

The order-averaged contributions also change with the dose. At the logged amounts, moving from LIM1 to UCC reduces OH error by 1.03 pp. The shift rates contribute −2.55 pp, the equilibrium ratios +2.80 pp and the other O₂ exchange rates −1.32 pp. For GC products, shifts add 13.34 pp of error, equilibrium removes 13.87 pp and the other exchange rates add 7.24 pp. Including the smaller branching and capture terms gives a net **increase** of 6.46 pp for GC, compared with a **decrease** of 8.90 pp at the inferred doses. Against M3, the shift and equilibrium contributions to the nominal GC error are +15.86 and −19.49 pp. The joint result reflects the starting bias of each model.

The [300 grid results](../results/effects/chamber_grid.csv) cover 12 models with five multipliers for effective HONO (0.50 to 1.50) and five evenly spaced schedules between nominal and inferred feed amounts. These 25 settings per model are a deterministic robustness check. They have no probability weights.

| Reference | UCC has lower OH error | Lower HO₂* error | Lower GC error | Lower ΔCO error |
|:--|--:|--:|--:|--:|
| M1 | 25/25 | 25/25 | 23/25 | 25/25 |
| M2 | 12/25 | 25/25 | 16/25 | 0/25 |
| M3 | 4/25 | 0/25 | 17/25 | 25/25 |
| LIM1 | 24/25 | 25/25 | 12/25 | 25/25 |

**What would discriminate the chemistry?** A calibrated feed profile and independent HONO and photolysis constraints would reduce uncertainty in the OH comparison. Separately measured MVK, MACR, ISOPOOH, HPALD and HPCE would test the route assignments. Isomer-resolved Z and β populations would distinguish a change in equilibrium from a change in the speed of exchange. The Case I temperature curve remains an assumption. The reconstructed stationary rates also differ from [Novelli's bulk rates](chemistry.md#bulk-rates-and-interpretation). These results describe the implemented mechanisms under specified inputs. The differences between M2, M3 and LIM2 do not establish a unique mechanism from this experiment.

## 7. Inspect or reproduce an effect

Open the [offline explorer](../report/lim2-explorer.html) locally in a browser. On GitHub, download the raw file first. Choose the reference, LIM2 variant, dose and signal. The switch panel shows a previously integrated hybrid and lets you save its complete Fortran namelist. The Case I table lets you isolate the Eckart rate and the new K, compare the two worksheet estimates or hold K fixed. Select a measured signal to compare the earlier and updated models against SAPHIR and M3 after each feed. In section 04, select **Its earlier Case I pair** to compare the same change at 25 chamber settings. The order-averaged contributions always describe the full change from the original reference to the selected LIM2. For time series or edited inputs, see the [worked example](../readm.md).

| File | Convention |
|:--|:--|
| [Model index](../results/effects/models.csv) · [Namelist archive](../results/effects/models.zip) | 1,127 distinct inputs. The same chemistry can occur in multiple comparisons. `reference_capture` is the starting model with explicit capture. |
| [Runs](../results/effects/runs.csv) | 1,127 standard and 28 refined calculations per dose. `step_s` identifies the forcing interval. `koh` means inferred amounts and `logged` means nominal amounts. `err_*` are percentages. `mean_*` and `ratio_*` use paired samples. `F*` are cumulative ppbv. |
| [Allocated changes](../results/effects/effects.csv) | Filter to `order=average` and `case=both` and add the `initial` capture term to recover `complete`. The `first` and `last` rows show that single substitution at the start and end. Case I plus II recovers the group average. |
| [Additional controls](../results/effects/controls.csv) | Trial minus final LIM2. `other_shift` and `other_K` cross the RCC and UCC curves. `slow` divides exchange by five. `off` suppresses shifts. `old_hpald`, `gamma10` and `alpha90` test the product assumptions. |
| [Shift × equilibrium](../results/effects/interactions.csv) | Four absolute responses with the other inputs set to LIM2. The `interaction` row gives both new − new rate alone − new K alone + both old. |
| [Case I controls](../results/effects/case_i.csv) · [M3 distances](../results/effects/case_i_m3.csv) | Seven settings per LIM2 target and four schedules. Each M3 distance uses matched sample times. The denominators and previous inputs are described in the [Case I notes](case_i.md). |
| [Changes after each feed](../results/effects/case_i_windows.csv) · [Component means](../results/effects/case_i_products.csv) | Each interval starts at an isoprene addition. The predicted component means use the GC sample times. |
| [Earlier grid](../results/effects/previous_grid.csv) · [Earlier β and Z exposures](../results/effects/previous_exposure.csv) | For these two files only, the target names identify the Case II treatment and the Case I pair is the earlier one. The rows correspond to revision `fef6d2e`. |
| [Standard scores](../results/reports/all_scores.csv) | Here `nmae` is a fraction. Multiply by 100 for percent. The standard names `lim2` and `lim2_rcc` refer to UCC and RCC. |

Check the supplied aggregate results without chamber files from the repository root.

```sh
make check-effects
make check-paper
```

Repeat the integrations in a new directory with the original measurements and [software prerequisites](../readm.md). Use the same `OUT` throughout.

```sh
make campaign OUT=results/repeat JOBS=4
make paper-runs OUT=results/repeat JOBS=4
make effects OUT=results/repeat JOBS=4
make check-effects OUT=results/repeat
```

The campaign verifies the standard runs. The paper runs add the nominal sensitivity trials and the reaction accounting. The effects target integrates the factorial design, numerical checks and chamber grid. The reference report assets have their [own build instructions](../report/README.md).
