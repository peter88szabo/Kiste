# Why do LIM2-UCC and LIM2-RCC perform differently?

[Scientific report, pp. 31–54](../report/kiste.pdf#page=31) · [Plots](plots.md) · [Rate sources and equations](chemistry.md) · [How to run a model](../readm.md) · [Download the interactive comparison](../report/lim2-explorer.html)

**The strongest evidence is for a change in the supply and consumption of the first-generation Z-δ peroxy isomers.** LIM2-UCC reduces all seven errors relative to LIM1, M1 and the rounded Caltech comparison on 20 July with the inferred additions. M2 and M3 already supply much more of the reactive Case I isomer than M1. Relative to these two mechanisms, the faster LIM2 1,6-H shifts and the smaller equilibrium Z/β ratios pull in opposite directions. The choice of HPALD yield then becomes important for the remaining HO₂* and CO differences. M3 has the smaller error for six of the seven signals under these inputs.

[![Measurements and model trajectories for M3, LIM1, LIM2-RCC and LIM2-UCC](../results/study/plots/lim2_comparison.png)](../results/study/plots/lim2_comparison.pdf)

## 1. What the experiment can distinguish

The primary comparison uses the 20 July 2016 low-NO SAPHIR experiment in [Novelli et al. (2020)](https://acp.copernicus.org/articles/20/3333/2020/), with a mean NO mixing ratio of 126 pptv. All mechanisms receive the same three 120 s feeds and [chamber constraints](chamber.md). The first schedule infers 4.824, 5.192 and 5.536 ppbv isoprene from changes in OH reactivity. The second uses the nominal log amounts of 4.3, 4 and 4 ppbv. Keep the two analyses separate.

The table reports normalized mean absolute error (NMAE) in percent for the **inferred** case. For each instrument, the numerator sums the absolute model–observation differences over available pairs. The denominator sums the absolute observations. Lower is better. A difference of −2.4 percentage points (pp) means that the later model reduced that error by 2.4 points. No overall score combines the seven signals.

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
| [LIM2-RCC](../models/lim2-rcc.nml) | 33.61 | 20.12 | 30.64 | 3.40 | 22.24 | 10.93 | 29.19 |
| [LIM2-UCC](../models/lim2-ucc.nml) | 33.05 | 19.63 | 30.41 | 3.20 | 20.67 | 8.15 | 27.91 |

The asterisks indicate simulated instrument responses. The gas chromatograph (GC) constrains **MVK + MACR + ISOPOOH** at just 12 times. HPALD and the γ5 epoxide HPCE are outside this sum. The experiment cannot assign a product error to an individual carbonyl or measure an epoxide yield from these data. NMAE also differs from bias. At 314 paired OH samples the observed mean was 5.870 × 10⁶ molecules cm⁻³, compared with 4.375 for LIM1, 4.601 for RCC, 4.688 for UCC and 4.775 for M3 in the same units. UCC still underpredicts mean OH by 20.1%.

[![Differences in NMAE relative to each earlier model](../report/figures/model_differences.png)](../report/figures/model_differences.pdf)

## 2. Follow the reactive isomers

OH addition at C1 leads to Case I and addition at C4 to Case II. The first 1,6-H shift consumes the **Z-δ-OH peroxy radical** in each family. Its rate coefficient `k16` in s⁻¹ is distinct from the O₂ capture coefficient of the allyl radical formed *after* the shift. Both LIM2 versions use 0.77 s⁻¹ for Case I at 298 K. The Case II UCC value of **9.37 s⁻¹** and the RCC alternative of **6.12 s⁻¹** come from the corrected six-path sums. The [temperature table and workbook cells](chemistry.md#first-generation-z-δ-oh-peroxy-data) document the calculation. The chamber was warmer, 308.59–318.52 K. The arithmetic mean Case II rates are 22.33 and 14.44 s⁻¹ in UCC and RCC. A 298 K constant would change the experiment.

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
| LIM2-RCC | 10.80 | 11.88 | 99.6% | 65.8% | 2.592 | 3.370 |
| LIM2-UCC | 10.79 | 11.70 | 99.6% | 55.0% | 2.592 | 3.599 |

[![Equilibrium supply, Z depletion and the integrated 1,6-H flux](../report/figures/isomer_supply.png)](../report/figures/isomer_supply.pdf)

* **LIM1 → LIM2.** LIM1 has a high equilibrium Z/β ratio but a depleted Case II Z population. Restoring faster O₂ exchange replenishes Z. Together with the faster shift this adds 0.927 ppbv of Case II flux for UCC, while Case I falls by 0.100 ppbv. Dividing the LIM2 exchange rates in both directions by five at fixed K removes 0.92 ppbv of Case II flux and raises OH error by 2.86 pp. K alone cannot explain this change.
* **M1 and Caltech → LIM2.** M1 uses the published S3 temperature expressions. The separate Caltech file uses rounded Tier-2 anchors. In M1, Case I tracks its equilibrium estimate closely, but that estimate is very low. Raising K greatly increases Z supply. Case I shift flux becomes four times as large in UCC. This is the largest reason for the improvement over M1. M1 and M2 use the same intrinsic shifts and 40% HPALD fraction. Their large separation provides an independent test of the exchange explanation.
* **M2 and M3 → LIM2.** Both already use York exchange. M3 and UCC shift almost the same total amount, 6.212 and 6.191 ppbv, respectively. UCC diverts about 0.45 ppbv away from Case I and adds 0.43 ppbv in Case II. Similar totals conceal different HPALD and di-HPCARP production. M3 gives 75% HPALD in both families, M2 gives 40%, and UCC gives 85% and 50%.
* **York MCM and Novelli MCM → LIM2.** Each starts near 3.06 ppbv of total shift flux. Faster intrinsic shifts are the dominant improvement. The York comparison also separates the Novelli changes to photochemistry and di-HPCARP chemistry. Against the earlier Tier-2 split, the product fractions already match, so the improvement comes primarily from first-generation kinetics.
* **M0** removes the exchange network and additional 1,5-H routes. It cannot serve as a clean 1,6-H knockout. Restoring the exchange graph with both 1,6-H shifts still suppressed (`no16_york`) gives 60.97% OH error. Turning off only the two shifts on UCC increases its OH error by 27.95 pp. The corresponding individual increases are 12.05 pp for Case I and 13.47 pp for Case II. The difference between the combined and individual changes measures interaction.

In the [seven-species loss budget](../results/reports/peroxy_fates.csv), the combined 1,6- and 1,5-H routes account for 45.71% of primary loss in LIM1, 49.41% in RCC, 50.84% in UCC, 51.64% in M2 and 50.96% in M3. The 1,6-H route alone accounts for 40.73% in LIM1 and 46.70% in UCC. The denominator excludes redissociation and dilution. This fraction and the gross flux answer different questions.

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
| York MCM → UCC | −16.58 | +3.05 | — | −0.07 | −0.004 | +1.62 | −11.98 |
| Novelli MCM → UCC | −16.75 | +3.08 | — | +0.03 | −0.004 | — | −13.64 |
| M1 → UCC | −4.27 | −8.15 | −0.11 | −0.41 | −0.005 | — | −12.96 |
| Caltech → UCC | −3.73 | −8.34 | −0.13 | −0.40 | −0.005 | — | −12.60 |
| M2 → UCC | −3.33 | +3.54 | — | +0.07 | −0.010 | — | +0.27 |
| M3 → UCC | −3.06 | +3.19 | — | +0.40 | −0.007 | — | +0.52 |
| LIM1 → UCC | −3.05 | +3.36 | −2.83 | +0.13 | −0.008 | — | −2.41 |
| Tier-2 split → UCC | −3.13 | +3.08 | −2.77 | — | −0.008 | — | −2.82 |
| M1 → RCC | −3.38 | −8.38 | −0.18 | −0.44 | −0.005 | — | −12.39 |
| M2 → RCC | −2.85 | +3.66 | — | +0.03 | −0.010 | — | +0.84 |
| M3 → RCC | −2.62 | +3.31 | — | +0.41 | −0.007 | — | +1.09 |
| LIM1 → RCC | −2.68 | +3.47 | −2.73 | +0.11 | −0.008 | — | −1.84 |

The **Case I** contribution to the change in K explains −8.14 of the −8.15 pp improvement over M1. Relative to LIM1, the Case I and II shift contributions are −2.484 and −0.569 pp, respectively. Their K contributions are +2.896 and +0.459 pp. The large Case II flux gain relative to LIM1 comes mainly from the other exchange rates. These add 0.907 ppbv of Case II flux on average. A large intrinsic rate and a large rate *effect on the error* need not occur in the same family.

[![Order-averaged changes in model errors for each group](../report/figures/contributions.png)](../report/figures/contributions.pdf)

For the GC sum, k₁₆, K and other exchange contribute −10.66, +9.17 and −9.33 pp against LIM1. Against M3 they contribute −5.26, +7.55 and 0 pp. The product partition adds +0.50 pp to the M3 comparison. A different sequence can give a different answer. For example, with all other groups already set to UCC, switching the M3 shifts alone at the old K raises GC error from 6.00% to 11.73%. At the new K the same switch reduces error from 25.19% to 8.15%. The [double difference](../results/effects/interactions.csv) is −22.77 pp. This includes nonlinearity of absolute errors when a prediction crosses the observations. It cannot all be interpreted as chemical synergy.

### How much does 9.37 change the result?

The two mixed rows below exchange only the Case II rate or equilibrium curve, leaving the rest of LIM2 unchanged. Each row uses the full temperature dependence. The first and last rows are the paired models intended for use.

| k₁₆(T) | K(T) | Mean OH, 10⁶ cm⁻³ | Case II shifts, ppbv | OH NMAE | HO₂* NMAE | GC NMAE | ΔCO NMAE |
|:--|:--|--:|--:|--:|--:|--:|--:|
| RCC | RCC | 4.601 | 3.370 | 33.613 | 20.123 | 10.934 | 29.194 |
| UCC | RCC | 4.691 | 3.606 | 33.029 | 19.617 | 8.067 | 27.875 |
| RCC | UCC | 4.597 | 3.361 | 33.636 | 20.143 | 11.060 | 29.246 |
| UCC | UCC | 4.688 | 3.599 | 33.045 | 19.632 | 8.148 | 27.913 |

The rate curve alone lowers OH error by 0.584 pp and GC error by 2.867 pp. K alone raises those errors by 0.023 and 0.126 pp. The paired change lowers them by 0.567 and 2.786 pp. A roughly 55% larger intrinsic rate at chamber temperatures produces only 6.8% more Case II shift flux. Faster consumption reduces the available Z population. Use the paired UCC curve as the preferred electronic structure estimate. The slightly smaller error of one crossed calculation is insufficient grounds for mixing methods.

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
| Add Case I rate | 30.58 | 14.30 | 29.35 | 3.05 | 15.26 | 9.80 | 24.88 |
| Add Case I equilibrium | 32.63 | 16.91 | 30.23 | 3.05 | 20.21 | 7.41 | 29.37 |
| Add α/γ split | 33.06 | 19.60 | 30.32 | 3.26 | 20.68 | 8.16 | 27.55 |
| Add γ5, full LIM2-UCC | 33.05 | 19.63 | 30.41 | 3.20 | 20.67 | 8.15 | 27.91 |

The UCC pair raises M3 Case II shift flux from 3.165 to 3.606 ppbv, an increase of 13.9%. With the old yields it forms 4.987 ppbv HPALD. The full UCC calculation forms only 4.003 ppbv despite almost the same Case II flux. In the sequence above, adding the Case I equilibrium reduces Case I shift flux from 3.360 to 2.577 ppbv and raises OH error by 2.05 pp. The revised capture split raises HO₂* error by 2.69 pp and improves CO error by 1.82 pp. The order-averaged contributions above allow for other sequences.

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

**Replace the capture split.** In the order average going from LIM1 to UCC this produces 0.910 ppbv more HPALD and 0.943 ppbv less di-HPCARP. It reduces HO₂* error by 2.64 pp and raises ΔCO error by 2.78 pp. Relative to M3 it produces 0.541 ppbv less HPALD and 0.549 ppbv more di-HPCARP, raises HO₂* error by 2.39 pp and lowers ΔCO error by 1.49 pp. In the implemented network HPALD photochemistry supplies HO₂, while the di-HPCARP route produces CO. The resulting HO₂ also affects OH through reaction with NO.

**Change HPALD at fixed net HPCE.** Start from UCC and restore just one old net HPALD yield H. Set α = H and eγ = Y(HPCE)/(1 − H). Di-HPCARP balances the probability. The [control rows](../results/effects/controls.csv) are *trial minus final LIM2*. They answer a different question from the order averages.

| Restored fraction | Gross HPALD change, ppbv | OH, pp | HO₂*, pp | GC, pp | ΔCO, pp |
|:--|--:|--:|--:|--:|--:|
| LIM1 I, 50% | −0.890 | −0.223 | +2.540 | −0.096 | −2.806 |
| LIM1 II, 50% | 0 | 0 | 0 | 0 | 0 |
| M1/M2 I, 40% | −1.147 | −0.282 | +3.282 | −0.116 | −3.591 |
| M1/M2 II, 40% | −0.352 | +0.165 | +1.393 | +0.311 | −1.013 |
| M3 I, 75% | −0.253 | −0.067 | +0.717 | −0.031 | −0.806 |
| M3 II, 75% | +0.876 | −0.349 | −3.370 | −0.698 | +2.647 |

At fixed capture fractions the separate `gamma10_II` trial assigns 10% of γ captures to HPALD, taken from di-HPCARP. It lowers HO₂* error by 0.689 pp and raises CO error by 0.519 pp. The `alpha90` tests leave 10% of α unassigned, making them missing-product tests. The [sensitivity analysis](sensitivity.md) also distinguishes formation yields from photolysis and OH loss.

**Enable γ5 at fixed HPALD.** The V3 text gives **0.02% of γ in I** and **2.5% of γ in II** at 300 K and 760 Torr. These imply 0.003% and 1.25% of total capture. They are held constant in the simulation. UCC yields 0.078 and 44.993 pptv of cumulative HPCE formation, or 99.83% from Case II. Together this is about 0.728% of the total 1,6-H flux. Turning on both branches as the last change gives −0.01025 pp OH and +0.35978 pp ΔCO. A 2 s calculation with tighter tolerances gives −0.01026 and +0.35978 pp. The Case I effect alone is comparable to the numerical variation. The alternative 0.25% reading of the Case I figure remains a [separate model](../models/lim2_fig3.nml).

UCC forms **4.003 ppbv HPALD, 2.143 ppbv di-HPCARP and 0.045 ppbv HPCE** over the three additions. These are accumulated reaction events. Concentrations reflect subsequent chemistry and dilution. HPCE currently has no prescribed follow-up chemistry apart from optional loss. The chamber data cannot validate that assumption.

## 5. Which reactions actually change the measured signals?

[![Selected OH production routes and predicted components of the product signal](../report/figures/channel_budget.png)](../report/figures/channel_budget.pdf)

The [Fortran replay](../src/reaction_budget.f90) evaluates all 1,959 reaction rates at each measured minute. The [accounting script](../tools/reaction_budget.py) checks seven stoichiometric sums against the chemical derivatives. Replaying a trajectory gives a second way to explain the response after the input substitutions above.

**OH.** Let P and L be mean gross chemical production and loss on the OH samples, C the paired mean OH, D = P − L, and λ = L/C. Bars denote midpoints of the two model values. The exact identity ΔC = (ΔP − ΔD − C̄ Δλ)/λ̄ retains transient storage. This λ includes reactions with ISOPOOH and uses the OH sample times. The measured reactivity operator has a different definition.

| UCC minus | HO₂ + NO | OH from shift products | Other sources and storage | Isoprene sink | Other sinks | Δ mean OH |
|:--|--:|--:|--:|--:|--:|--:|
| LIM1 | +0.147 | +0.038 | +0.031 | +0.101 | −0.004 | +0.313 |
| M1 | +0.383 | +0.206 | +0.311 | +0.406 | −0.048 | +1.258 |
| M2 | +0.131 | −0.085 | −0.081 | −0.003 | 0.000 | −0.037 |
| M3 | −0.085 | +0.032 | −0.034 | −0.024 | +0.024 | −0.087 |
| RCC | +0.019 | +0.022 | +0.017 | +0.027 | +0.002 | +0.088 |

All terms are in 10⁶ molecules cm⁻³. Against LIM1 the strongest contributions are more HO₂ + NO recycling and less OH removal by isoprene. Against M3 that recycling term alone is almost as large as the entire OH deficit. These are coupled budget terms. They explain a change in mean concentration, while the switch calculations explain a change in pointwise error.

**GC sum.** From LIM1 to UCC the predicted sum falls from 1.8493 to 1.6604 ppbv. About 88% of that fall comes from MACR, 0.4809 to 0.3147 ppbv. Less Case II β peroxy is available to react with NO (York reaction 429). The feed to the alkoxy radical ISOPDO falls by 0.269 ppbv. Formation of MACR through its decomposition (431) falls by 0.284 ppbv and formation via the competing β 1,5-H shift (1583) by 0.054 ppbv. Gross MACR formation decreases by 0.344 ppbv, partly offset by 0.169 ppbv less chemical loss. The integrated terms are evaluated up to each GC time and then averaged. Against M1 the largest difference is instead MVK, which accounts for about 64% of the 0.759 ppbv decrease. The individual components are model predictions.

[OH decomposition](../results/reports/oh_difference.csv) · [Full reaction budget](../results/reports/reaction_budget.csv) · [Channel integrals](../results/reports/channel_budget.csv)

## 6. Does the ranking survive a change of chamber inputs?

[![OH and product error differences across the feed and effective HONO grid](../report/figures/chamber_grid.png)](../report/figures/chamber_grid.pdf)

On the **nominal** schedule UCC and M3 have OH errors of 30.13% and 30.06%. The product ranking changes. UCC has 19.01% GC error against 21.05% for M3, 16.49% for RCC and 10.67% for LIM1. With nominal amounts on [18, 19 and 20 July](low_no.md#comparing-delivery-schedules-and-experiments), the UCC–M3 OH margins are below 0.08 pp on each day. M3 gives smaller HO₂* errors and UCC smaller GC and ΔCO errors on each. With inferred amounts, excluding the first injection interval used for the effective HONO estimate leaves 199 OH pairs. The OH errors are 36.05% for LIM1, 34.87% for RCC, 34.38% for UCC and 33.51% for M3. The later samples still include products of the first injection.

The [300 grid results](../results/effects/chamber_grid.csv) cover 12 models with five multipliers for effective HONO (0.50 to 1.50) and five evenly spaced schedules between nominal and inferred feed amounts. These 25 settings per model are a deterministic robustness check. They have no probability weights.

| Reference | UCC has lower OH error | Lower HO₂* error | Lower GC error | Lower ΔCO error |
|:--|--:|--:|--:|--:|
| M1 | 25/25 | 25/25 | 23/25 | 25/25 |
| M2 | 12/25 | 25/25 | 16/25 | 0/25 |
| M3 | 4/25 | 0/25 | 17/25 | 25/25 |
| LIM1 | 24/25 | 25/25 | 12/25 | 25/25 |

**What would discriminate the chemistry?** A calibrated feed profile and independent HONO and photolysis constraints would reduce uncertainty in the OH comparison. Separately measured MVK, MACR, ISOPOOH, HPALD and HPCE would test the route assignments. Isomer-resolved Z and β populations would distinguish a change in equilibrium from a change in the speed of exchange. The Case I temperature curve remains an assumption. The reconstructed stationary rates also differ from [Novelli's bulk rates](chemistry.md#bulk-rates-and-interpretation). These results describe the implemented mechanisms under specified inputs. The differences between M2, M3 and LIM2 do not establish a unique mechanism from this experiment.

## 7. Inspect or reproduce an effect

Open the [offline explorer](../report/lim2-explorer.html) locally in a browser. On GitHub, download the raw file first. Choose the reference, LIM2 variant, dose and signal. The switch panel shows a previously integrated hybrid and lets you save its complete Fortran namelist. The order-averaged contributions always describe the full change from the original reference to the selected LIM2. For time series or edited inputs, see the [worked example](../readm.md).

| File | Convention |
|:--|:--|
| [Model index](../results/effects/models.csv) · [Namelist archive](../results/effects/models.zip) | 1,127 distinct inputs. The same chemistry can occur in multiple comparisons. `reference_capture` is the starting model with explicit capture. |
| [Runs](../results/effects/runs.csv) | 1,127 standard and 28 refined calculations per dose. `step_s` identifies the forcing interval. `koh` means inferred amounts and `logged` means nominal amounts. `err_*` are percentages. `mean_*` and `ratio_*` use paired samples. `F*` are cumulative ppbv. |
| [Allocated changes](../results/effects/effects.csv) | Filter to `order=average` and `case=both` and add the `initial` capture term to recover `complete`. The `first` and `last` rows show that single substitution at the start and end. Case I plus II recovers the group average. |
| [Additional controls](../results/effects/controls.csv) | Trial minus final LIM2. `other_shift` and `other_K` cross the RCC and UCC curves. `slow` divides exchange by five. `off` suppresses shifts. `old_hpald`, `gamma10` and `alpha90` test the product assumptions. |
| [Shift × equilibrium](../results/effects/interactions.csv) | Four absolute responses with the other inputs set to LIM2. The `interaction` row gives both new − new rate alone − new K alone + both old. |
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
