# Chemistry and kinetic sources

## Scope of the comparison

Kiste advances the detailed **isoprene export** of the [Master Chemical Mechanism v3.3.1](https://mcm.york.ac.uk/MCM/). The archived [York KPP export](../model/mcm_latest_export.eqn) supplies 1,944 reactions for 610 active species. The full multi-VOC MCM is larger. Treat data and code licensing separately and retain the MCM citation supplied in the export, including [Jenkin et al. (1997)](https://doi.org/10.1016/S1352-2310(96)00105-7), [Saunders et al. (2003)](https://doi.org/10.5194/acp-3-161-2003) and [the v3.3.1 isoprene scheme](https://doi.org/10.5194/acp-15-11433-2015).

This project retains a single KPP network and applies one [model file](../models/README.md) at a time. The [extensions](../model/kiste.eqn) add 15 reactions, two post-shift allyls, two hydroperoxy epoxides, two unassigned accounting species, a redundant RO₂ sum and a unity background reactant. Switching mechanisms zeroes the alternative paths. The original York equations remain intact.

The generated kernel also tracks ten cumulative reaction extents. They advance with the reactions at the internal Rosenbrock stages and never enter a rate law. This gives 627 integrated variables comprising 616 selectable species and tracers, one RO₂ sum and ten integrals. The background reactant is fixed at unity. The initial OH addition and the following product channels keep separate reaction indices.

The first-generation and second-generation choices answer different questions.

1. OH attack creates cis and trans adducts. Reversible O₂ addition distributes each family across E-δ, β and Z-δ peroxy radicals. Only the Z-δ member of each family takes the targeted 1,6-H shift. The initial OH addition fractions in the export are 0.576 for C1, 0.340 for C4 and 0.084 for other channels.
2. The 1,6-H shift generates a hydroperoxy allyl radical. Its subsequent O₂ capture branches between α and γ. The γ5 yield is conditional on γ capture. Applying that number directly to all primary Z-δ radicals would overestimate HPCE formation.
3. HPALD photochemistry, di-HPCARP loss, ISOPOOH, IEPOX and later products affect radical and carbonyl signals on different timescales. This is why the calculation keeps the MCM downstream network and reports individual reaction fluxes as well as products.

| Quantity | I, OH on C1 | II, OH on C4 |
|---|---|---|
| cis / trans adduct | CISOPA / TISOPA | CISOPC / TISOPC |
| E-δ, β, Z-δ peroxy | ISOPAO2, ISOPBO2, CISOPAO2 | ISOPCO2, ISOPDO2, CISOPCO2 |
| Post-shift allyl | ZZOH1 | ZZOH4 |
| δ-HPALD | C5HPALD1 | C5HPALD2 |
| di-HPCARP peroxy | C536O2 | C537O2 |
| di-HPCARP shift products | DHPMEK + CO + OH | DHPMPAL + CO + OH |
| γ5 epoxide | HPCE1 + OH | HPCE4 + OH |

## Novelli mechanisms

[Novelli et al. (2020)](https://acp.copernicus.org/articles/20/3333/2020/) Table 2, section 2.4, Figs. 4–5 and the [supplement](https://acp.copernicus.org/articles/20/3333/2020/acp-20-3333-2020-supplement.zip) are the chamber references. The local supplementary file is `../acp-2019-794_SI.pdf`. Tables S2–S5 assign the modifications to the MCM. Table S8 gives the eight exchange pairs.

* **York MCM** uses the mechanism's native J20 chemistry and `K14ISOM1`. Chamber constraints also apply to this selection.
* **Novelli MCM** retains York exchange and the two native 1,6-H paths. All paper variants use the MACR-based HPALD photolysis frequency `100 × JMACR`, PACALD `2 × JMACR` and the Table S3–S5 aldehyde shift `6.5e−53 T^20.52 exp(1669/T)` in s⁻¹. J20 for HVMK and HMAC remains unchanged. The SI expression gives 10.38 s⁻¹ at 298 K and 11.47 s⁻¹ at 300 K. The theoretical Table 3 value is 11.8 s⁻¹ at 300 K.
* **M0** removes primary adduct formation, exchange, the targeted 1,6-H shifts and 1,5-H losses of ISOPBO2, ISOPDO2 and C524O2. Table S2's four direct formation fractions are 0.14, 0.41, 0.09 and 0.28. A separate normalized control preserves the nominal total rate exactly.
* **M1** uses the eight Caltech forward and reverse rates and both temperature laws in S3. **M2** restores MCM exchange. **M3** changes the product split to 75% HPALD. These are the paper's MCM modifications. They represent the HPALD products by the δ isomers and leave HPCE off.
* **LIM1**, the Leuven Isoprene Mechanism 1 calculation in Fig. S5, uses the eight LIM1 exchange pairs printed in Table S8 and Eqs. 3a and 3b of [Peeters et al. (2014)](https://doi.org/10.1021/jp5033146). The direct product fractions are 0.50 HPALD and 0.50 di-HPCARP in both families. At 298.15 K the two intrinsic rates round to the 0.5 and 5.8 s⁻¹ of Table 2.
* **LIM2**, Leuven Isoprene Mechanism 2 in this project, uses the revised peroxy data and explicit capture scheme below. It postdates the Novelli experiment. The [Tier-2 branching comparison](../models/tier2_branching.nml) retains the earlier Python study's rounded anchors and 85/50% HPALD hypothesis with the legacy York exchange divided by five. [Caltech](../models/caltech.nml) is a second comparison to rounded Tier-2 anchors. Use M1 for the published S3 expressions.

### First-generation exchange in LIM1

The forward column gives k₊ in units of 10⁻¹² cm³ molecule⁻¹ s⁻¹. Each entry is multiplied by [O₂] for the first-order forward reaction. The reverse rate k₋ is in s⁻¹. The last column identifies the forward and reverse reactions of the York isoprene export. Using the printed rounded Table S8 values matters because dividing each unrounded York coefficient by five gives slightly different reverse rates.

| Pair in S8 | Adduct ⇌ peroxy | k₊ | k₋ | York reactions |
|---:|:--|--:|--:|:--|
| 1 | TISOPA ⇌ ISOPAO2 | 0.5 exp(−480/T) | 5.7 × 10¹³ exp(−9028/T) | 1566 / 1574 |
| 2 | TISOPA ⇌ ISOPBO2 | 0.6 | 1.7 × 10¹⁵ exp(−10743/T) | 1565 / 1573 |
| 3 | CISOPA ⇌ ISOPBO2 | 0.6 | 1.7 × 10¹⁵ exp(−11322/T) | 1564 / 1572 |
| 4 | CISOPA ⇌ CISOPAO2 | 0.7 | 1.0 × 10¹⁵ exp(−9838/T) | 1567 / 1575 |
| 5 | CISOPC ⇌ CISOPCO2 | 0.4 | 6.1 × 10¹⁴ exp(−10254/T) | 1571 / 1579 |
| 6 | CISOPC ⇌ ISOPDO2 | 0.7 | 2.1 × 10¹⁵ exp(−11705/T) | 1568 / 1576 |
| 7 | TISOPC ⇌ ISOPDO2 | 0.7 | 2.1 × 10¹⁵ exp(−11569/T) | 1569 / 1577 |
| 8 | TISOPC ⇌ ISOPCO2 | 0.5 exp(−480/T) | 4.2 × 10¹³ exp(−9984/T) | 1570 / 1578 |

### Intrinsic Z-δ peroxy 1,6-H rates

All intrinsic rates use kelvin. The coefficient form is `A exp(−B/T + C/T³)` in s⁻¹.

| Shape | Case I (A, B, C) | Case II (A, B, C) |
|---|---|---|
| MCM | 8.14e9, 8591, 1.00e8 | 2.20e10, 8174, 1.00e8 |
| LIM1 | 3.56e10, 8591, 1.027e8 | 1.07e11, 8174, 1.00e8 |
| Caltech S3–S5 | 5.00e15, 12200, 1.00e8 | 2.20e9, 7160, 1.00e8 |

## First-generation Z-δ-OH peroxy data

The following sources are relative to the project root. They are private working inputs and are not required to run the solver.

**Case I.** Both LIM2 presets use **1.198045 s⁻¹** with Eckart tunnelling and **K = [Z]/[β] = 0.005** at 298 K. The [Case I source check](case_i.md) shows the seven path contributions, identifies the workbook cells and explains why K remains provisional. The model uses the reported rate directly, including its tunnelling correction. No SCT value enters the model.

The February files give one temperature. The working extrapolation is `k(T) = 1.198045 × f(T)/f(298)`, where `f` is the Case I LIM1 shape above, and `K(T) = 0.005 exp[1653(1/298 − 1/T)]`. The 1653 K slope comes from the earlier Liu expression. Neither temperature dependence was determined from the February calculation. To hold just one quantity fixed, set `shift='constant'` or `dh_over_r_k=0` in `&case_i`. The two constants and both shapes can be changed without recompiling. The historical `equilibrium='liu'` option retains its original meaning for older input files.

**Case II.** The relevant supporting collection is `../../Eval_Keq_and_Rates/Supplementary_Material_Final_2022.pdf`, under the Case 2 equilibrium and 1,6-H rate tables. The solver uses the final summed rates with tunnelling. The two versions pair a rate with the corresponding equilibrium constant. The best estimate in [LIM2-UCC](../models/lim2-ucc.nml) is the UCCSD(T) pair. [LIM2-RCC](../models/lim2-rcc.nml) keeps the alternate pair. No tunnelling factor is applied a second time.

| T (K) | RCC rate (s⁻¹) | RCC Z/β | UCC rate (s⁻¹) | UCC Z/β |
|---:|---:|---:|---:|---:|
| 280 | 2.10 | 0.00761 | 3.14 | 0.00753 |
| 290 | 3.82 | 0.00881 | 5.82 | 0.00870 |
| 295 | 5.13 | 0.00945 | 7.85 | 0.00933 |
| 298 | 6.12 | 0.00985 | 9.37 | 0.00972 |
| 305 | 9.12 | 0.01081 | 14.02 | 0.01066 |
| 310 | 12.10 | 0.01154 | 18.68 | 0.01137 |
| 320 | 21.01 | 0.01307 | 32.56 | 0.01287 |

The sums can be checked in the local LibreOffice workbook `../../Eval_Keq_and_Rates/Remove_duplicate_rates_from_final_list.ods`. In Sheet1 the 298 K UCCSD(T) row gives `K6 = SUM(C6:J6) = 9.373800358` s⁻¹. The RCCSD(T) row gives `K18 = SUM(C18:J18) = 6.118200204` s⁻¹. Six retained contributions enter each sum after removing duplicate transition states. The older `Summary_2022_09_01.xlsx` first sheet, E8, still has the uncorrected 10.98267 s⁻¹ UCC value. The final SI, page 7, rounds the corrected sums to 9.37 and 6.12. All seven corrected temperature nodes agree at the printed precision. The 2023–2024 HPALD supplements treat the downstream chemistry.

The solver interpolates the natural logarithm of each positive quantity linearly in 1/T. It stops outside the tabulated range. At 298 K the same SI gives 0.059 s⁻¹ (RCC) and 0.102 s⁻¹ (UCC) without tunnelling. Those values help distinguish the table columns. The DFT and individual transition-state tables are separate calculations.

**Application of the equilibrium.** The external data specify a ratio. They do not determine four individual exchange coefficients. Kiste leaves both addition coefficients and β redissociation unchanged, and sets `k−Z = (k+Z/k+β) k−β / K` for the cis pair. The compartment populations then evolve kinetically. NO, HO₂, RO₂ and H shifts can move Z/β away from equilibrium. The `Keq` sensitivity varies just this chosen reverse coefficient.

For the matched comparisons `equilibrium='lim1'` and `equilibrium='caltech'` preserve the ratios from the two old schemes while the remaining exchange coefficients move to York. The formula for each cis pair is `K=(k+Z/k+β)(k−β/k−Z)`. Thus the exchange term measures the other kinetic changes at fixed Z/β. It includes the E and β channels. A separate control divides **every** York exchange rate by five at the new ratios, isolating the overall timescale.

On 20 July, the 385 recorded temperatures span 308.59–318.52 K. The resulting Case II rates are 17.24–30.06 s⁻¹ for UCC and 11.18–19.40 s⁻¹ for RCC. The 298 K inputs are reference values.

## Second generation

The α product assignment follows [Szabó et al. (2024)](https://doi.org/10.1039/D4CP02106A), locally `../../Papers_own/Alpha-chemistry_2024.pdf`. The nearly quantitative net α yield of δ-HPALD + HO₂ includes prompt and thermal populations. These two components are combined at chamber timescales. The α and γ capture fractions and 300 K total capture rates follow [Szabó et al. (2026)](https://doi.org/10.1021/acs.jpca.6c01766), locally `../../Papers_own/Capture_2026.pdf`.

For γ chemistry the source is `../../ZhenLie_project/Manuscript_SecondGen_2026/2ndGenPeroxyChem_Szabo_V3_2026_12_04.docx`, Master Equation Modeling, Figs. 3–4. The text gives the following 300 K and 760 Torr inputs. The Case I text value has priority. The Fig. 3 reading is approximate and is a sensitivity case only.

| Quantity | Case I | Case II |
|---|---:|---:|
| Total allyl capture (cm³ molecule⁻¹ s⁻¹) | 2.4e−11 | 1.3e−11 |
| α / γ fraction | 0.85 / 0.15 | 0.50 / 0.50 |
| HPCE fraction within γ | 0.0002 | 0.025 |
| γ5 sensitivity range within γ | 0.0001–0.007 | 0.01–0.06 |
| Net HPALD per captured allyl | 0.85 | 0.50 |
| Net di-HPCARP per captured allyl | 0.14997 | 0.48750 |
| Net HPCE per captured allyl | 0.00003 | 0.01250 |

In the model `Y(HPALD) = α hα + γ hγ`, `Y(HPCE) = γ eγ`, `Y(di-HPCARP) = γ (1 − hγ − eγ)` and `Y(unassigned) = α (1 − hα)`. Their sum is one. Multiplication by `k_capture [O₂]` gives the four first-order allyl loss coefficients. Explicit formation and consumption of ZZOH1 and ZZOH4 replace the native direct 1,6-H products. Reaction numbers 1580, 1581, 1904 and 1905 are zero in all resolved runs.

The γ2 to γ4 process and the rapid subsequent O₂ addition are represented by net branching. The model diverts prompt γ5 to HPCE + OH. Default γ-derived HPALD is zero. HPCE is tracked with dilution and optional loss. No follow-up OH yield or unverified epoxide mechanism is assigned. Both total capture and conditional yields are held at their reference values under varying chamber conditions. A new measured or computed pressure and temperature surface would be needed to remove that approximation.

### Which effects are separable?

With `hpald_from_alpha=1` and `hpald_from_gamma=0`, the net HPALD yield equals α exactly. Changing α at fixed conditional γ5 also changes the number of γ captures available for epoxide production. A test of the **net** HPALD yield at fixed net HPCE therefore sets the desired HPALD fraction H and adjusts the conditional probability to `eγ = Y(HPCE)/(1−H)`. The change in HPALD is balanced by di-HPCARP. Additional tests vary the conditional yields at fixed α and γ. The [factor analysis](lim2_effects.md) explains why these diagnostic contrasts are reported separately from the total model difference.

## Bulk rates and interpretation

[Peeters et al. (2009)](https://doi.org/10.1039/B908511D), [Crounse et al. (2011)](https://doi.org/10.1039/C1CP21330J), the LIM1 supporting information section S4 and [Teng et al. (2017)](https://doi.org/10.1021/jacs.6b12838) motivate distinguishing the intrinsic Z rate, steady-state availability and observed bulk conversion. Kiste reports all three.

* `k16_C1_s` and `k16_C4_s` multiply the corresponding Z number concentrations to give `F16_C1` and `F16_C4`.
* `kbulk_C1_s` and `kbulk_C4_s` divide those fluxes by their own E + β + Z pools. `kbulk_s` uses the sum of both fluxes over the sum of both pools. Values are set to zero for an empty pool. `pool_weighted_kbulk_s` in the summary divides sums across all analysis rows.
* `kbulk_ss_s` uses an independent steady-state solution for each five-species family. The two adducts feed E, β and Z under the current NO, NO₃, HO₂ and RO₂ concentrations. The calculation includes β 1,5-H and Z 1,6-H competition. The weighted estimate is `0.576 fZ₁ k₁ + 0.340 fZ₄ k₄` using each family's own Z fraction. `kbulk_ss_298_s` repeats this diagnostic with 298 K rate constants at the same bath number concentrations. Neither estimate changes the chamber ODE.

These definitions and the missing zero-air fit affect direct comparisons with the rounded Table 2 bulk values. See the [run assessment](low_no.md) for numerical differences.

## Independent stationary benchmark

Use `make bulk-check` to reproduce the [controlled peroxy loss scan](../results/bulk_rates.csv) without an EDF. [bulk_scan.f90](../src/bulk_scan.f90) calls the same five-species stationary balance as the chamber diagnostics. Each E, β and Z peroxy sees a common traditional sink ktr ranging from 0.010 to 0.100 s⁻¹ in steps of 0.001 s⁻¹. β also undergoes its 1,5-H shift and Z its 1,6-H shift. The scan repeats at 290, 295, 298, 300, 305, 310, 315 and 320 K. Identical M2 and M3 curves are expected because the downstream product split does not affect a prescribed sink.

The analytical comparator comes from [Peeters et al. (2014)](https://doi.org/10.1021/jp5033146), local `../../Papers/LIM1_Support_jp5033146_si_001.pdf`, Section S4 and Annex A. The individual expressions in Eqs. SB4 I and II give family-specific bulk rates in s⁻¹ for the supplied ktr in s⁻¹.

* Case I uses `9.498e7 exp(−7009/T) + 1.791e−7 exp(3722.5/T) ktr`.
* Case II uses `3.802e13 exp(−10745/T) + 5.816e−2 exp(476.3/T) ktr`.

The [comparison file](../results/reports/lim1_sb4.csv) uses the overlapping range of the two fits, 290–305 K, and the original Peeters weights 0.62 and 0.31 for both the stationary solution and SB4. The stationary calculation uses the printed Novelli S8 exchange coefficients, the Peeters temperature laws and York 1,5-H shifts. The approximations use the original LIM1 inputs and a reduced balance. The maximum difference over the 455 grid points is 3.58%. These approximate formulas are never extrapolated to the warmer 20 July experiment. The main chamber and diagnostic weighting uses York OH fractions 0.576 and 0.340.

## Interpretation of the wider reading

The supplied isoprene collection includes laboratory work, elementary-rate calculations, reduced models and regional applications. [Berndt et al. (2019)](https://doi.org/10.1038/s42004-019-0120-9) motivates tracking a potential C₅H₈O₄ product. Its experimental assignment and denominator differ from a yield conditional on γ capture. The EDF does not provide direct selectivity for HPCE. [Bates and Jacob (2019)](https://doi.org/10.5194/acp-19-9613-2019) and the [MAGRITTE mechanism](https://doi.org/10.5194/gmd-12-2307-2019) provide context for lumping and the influence of subsequent oxidation on radical budgets. The newer OH abstraction study in `../../Papers/2026_New_Hydrogen_Abstraction.pdf` concerns initial attack. The presets keep the initial York branching so that differences can be attributed to the requested post-addition chemistry. The reduced Tier-2 program supplied the experiment design and sensitivity definitions. Its lumped product rates are replaced by the corresponding MCM reactions.
