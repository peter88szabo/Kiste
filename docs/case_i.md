# Case I 1,6-H shift and Z/β equilibrium

Both [LIM2-UCC](../models/lim2-ucc.nml) and [LIM2-RCC](../models/lim2-rcc.nml) use the **seven-path Eckart sum of 1.198045 s⁻¹** and the **reported equilibrium ratio of 0.005** at 298 K. The rate can be reproduced to its printed precision. The equilibrium ratio remains provisional because the working sheets use different conformer inventories and offsets.

The UCC and RCC labels refer to the electronic structure treatment for **Case II**. Case I starts with OH addition to C1. The Z-δ-OH peroxy radical, `CISOPAO2`, undergoes a 1,6-H shift. The resulting hydroperoxy allyl radical then captures O₂. These are separate reactions. A first-order shift rate in s⁻¹ cannot be used as an O₂ capture coefficient.

## Which files establish the 298 K inputs?

Paths in this section are relative to `LIM1_reevol`. The private calculations remain outside the repository. The solver only needs the model files.

| Source | What it establishes |
|---|---|
| `Files_From_Jeremy/Some_files/Aims_summary_14_Feb_Debdutta.docx`, pp. 4–6 | The Case I report gives K = 0.005 and k = 1.198045 s⁻¹ at the unrestricted M06-2X-D3/aug-cc-pVTZ level with Eckart tunnelling. The SCT entry was provisional and is excluded throughout. |
| `Files_From_Jeremy/Some_files/rate_w_jnh_comments_7feb.xlsx` | `Reaction from A` gives the TS and reactant free energies and seven Eckart factors. `Sheet7` provides the common Boltzmann weights. Its final rate cell uses a different tunnelling treatment and is excluded. |
| `Files_From_Jeremy/Some_files/path1TS.zip` and `APRIME.zip` | The seven transition-state and 57 β minimum free energies match the workbook rows. The TS geometries put OH on the carbon adjacent to the methyl-substituted carbon and show H transfer to the terminal peroxy oxygen. |
| `Files_From_Jeremy/1tsz_lower_grid_size.xls` and `Smaller_grid_Eckart_1tsz_lower_grid_size.xls` | Both reproduce the **first** tunnelling factor, `Eckart!C26` = 197.6173. This is dimensionless. It must not be multiplied into the final sum a second time. |
| `Papers/REVOCS_Jozef_Peeters/REVOCS_status_RO2-isomerization_Jan. 22.docx` and `from_Jozef_Peeters/Run_Kq_constant.odt` | The earlier Liu ROHF-CCSD(T)-F12 estimate was 0.77 s⁻¹ and the recommended ratio was `2.14 exp(−1653/T)`. Revision `fef6d2e` used this pair. Here it serves as the previous-input control. |

The February calculation and the earlier electronic structure estimate differ in method. Agreement with a chamber time series alone cannot validate a particular electronic structure calculation. The separate `ZhenLie_project/data_on_First_peroxy_project/data2022-12.xlsx` workbook contains structure and energy tables. It does not supply a replacement seven-path Case I rate and equilibrium curve.

## Reconstructing the seven paths

Run `make audit-case-i` locally. Use `make audit-case-i JEREMY="/path/to/Files_From_Jeremy"` to select another copy. The [rate and equilibrium check](../tools/audit_case_i.py) uses the Python standard library. It reads the saved numbers directly and checks each TS and β energy against the Gaussian output. The [geometry check](../tools/case_i_geometry.py) uses NumPy. Both are read-only and neither starts a simulation.

For each TS j, its contribution is

$$
 k_j = \frac{k_B T}{h}
 \frac{\kappa_{j,\mathrm{Eckart}}\exp[-(G^\ddagger_j-G_0)/RT]}
 {\sum_i \exp[-(G_{Z,i}-G_0)/RT]} .
$$

All energies use the same zero, `Reaction from A!I1`. It cancels between numerator and denominator. The sum uses `B7:B42` for the 36 Z rows, `D7:D13` for the seven TS free energies and `G7:G13` for the Eckart factors. The weights can be checked against `Sheet7!M1:M36` and `L1:L7`. The TS log number follows the free energy match because the spreadsheet's path labels differ from the filenames.

| TS log | Workbook row | Imaginary frequency magnitude (cm⁻¹) | Eckart κ | Contribution (s⁻¹) |
|---:|---:|---:|---:|---:|
| 1 | 7 | 1828.14 | 197.62 | 0.398034688 |
| 2 | 8 | 1908.90 | 351.12 | 0.118102373 |
| 3 | 9 | 2009.26 | 746.91 | 0.094717780 |
| 4 | 10 | 1996.16 | 1400.40 | 0.090960677 |
| 5 | 11 | 1921.19 | 328.06 | 0.461744490 |
| 6 | 12 | 1932.52 | 573.19 | 0.031722543 |
| 7 | 13 | 2017.76 | 2114.10 | 0.002762650 |
| **Sum** | | | | **1.198045201** |

The saved `Reaction from A!P9` formula contains broken references upstream. Reproduction uses the thermal weights stored on Sheet7. The workbook uses RT = 591.82775 cal mol⁻¹, the conversion 627509 cal mol⁻¹ per hartree and a prefactor of 6.2125 × 10¹² s⁻¹. The Z sum is 0.1913066145. Gaussian reports thermochemistry at 298.15 K. The model follows the summary's 298 K convention and the published precision of that working value. Changing the thermal constants or substituting `Reaction from A!G4` changes the recomputed rate. This calculation reproduces the reported sum and does not establish a new rate law.

## What remains uncertain about K?

The physical definition is `K = [Z-δ-OH peroxy]/[β-OH peroxy]` within the Case I family. In an equilibrium calculation the two partition sums must use compatible conformer selection, statistical weights and energy references. Referencing each ensemble to its own minimum requires a single offset between the two minima. A common energy reference already includes that offset.

* The report describes 27 Z and 61 β conformers. The Cartesian document contains 28 Z and 57 β geometries. The rate worksheet lists 36 Z energies. These counts do not give a one-to-one assignment.
* `Sheet3!S1` equals `O1/Q1 × R2` = **0.0046106025**. Its 52 Z energy entries have 36 distinct printed values. The β weights start at `L2` and omit the unit contribution from `L1`.
* `Sheet4!O1` equals `K1/M1 × N2` = **0.0040186462**. There are 36 occupied Z weights and 55 occupied β weights. `I17` is blank, and the zero-energy β row is absent from the sum. The two sheets apply the same extra factor of 0.1084672071 to different sums.
* That factor matches `Sheet4!F1`. The difference `B1 − A1` is 0.002095 hartree or 1.31463135 kcal mol⁻¹. Its Boltzmann factor is `exp(−1314.63135/591.82775)`. Column A reproduces the `Sheet2` DFT energy plus zero-point energy column. Its minimum is A10. By contrast, the free energies used to construct the weights already share the minimum β free energy of −421.345108 hartree. The summary describes an offset between minima. The first-row difference does not compare the two column minima, and the extra offset would need a justification given the energy zero used in the weights.
* Directly summing the 36 rate-sheet Z rows and 57 `Sheet2!G` β rows using one common zero gives **0.02825**. That is a diagnostic of the inventory mismatch. There is no verified mapping of those rows to the intended unique conformers and degeneracies. We do not use that quotient as a new K.

The model therefore takes **0.005** from the February summary. The two worksheet values enter separate sensitivity runs. Their difference is not a statistical uncertainty interval. A reconciled list of unique Z and β conformers, degeneracies and free energies at several temperatures would allow an independent check.

### What can we match to actual structures?

We read all 92 structures in `Some_files/cartesian coordinates.docx`. The 57 β and seven transition structures match the final standard orientations in the corresponding Gaussian logs at the printed precision. In all three blocks OH is on C1, directly adjacent to the methyl-substituted carbon. The β structures carry peroxy at C2. The remaining structures have the terminal peroxy at C4 and the C1 and C4 groups on the same side of the double bond. In each TS one H is within 1.4 Å of both C1 and the terminal peroxy O.

The structural check uses the eight heavy atoms in connectivity order. For each pair it tests all 24 permutations of the labels of H atoms attached to the same carbon. It removes translations and minimizes the root mean square distance over proper rotations using all 17 atoms with equal weights. We group pairs below 0.001 Å and keep mirror matches separate. These are geometric comparisons, without an assignment of statistical degeneracies.

| Coordinate block | Records | Groups at this threshold | Groups with more than one record, by document entry |
|:--|--:|--:|:--|
| β peroxy | 57 | 56 | (9, 54) |
| Z-δ peroxy | 28 | 17 | (2, 12, 25), (3, 7, 17, 20), (4, 18), (6, 8, 19, 26), (11, 13), (14, 24) |
| Transition structures | 7 | 7 | None |

* β entries 9 and 54 match logs 9 and 58. Their separation after alignment is 0.000031 Å and both have G = −421.343422 hartree. These are the repeated values in `Sheet3!A16:A17`. The blank `Sheet4!I17` is consistent with dropping one copy. This is separate from the omission of the lowest β weight in **both** sheets.
* For Z, the largest separation within a group is 0.000200 Å. Mirror matches (11, 23), (13, 23), (15, 27) and (16, 22) are listed separately. Matching structures by their document number to the spreadsheet rows fails for some groups. For example, entries 2 and 12 superpose, but `Sheet3!C2` and `C12` differ.
* Sheet4 has 36 Z rows with 35 distinct energies. Relative to the shift worksheet, it repeats the energy at 2.351276 kcal mol⁻¹ above the β minimum and omits the one at 3.551701 kcal mol⁻¹. This explains why two 36-row calculations give different Z sums.

The geometry groups alone cannot establish the partition function. We need the Z frequency outputs, a structure-to-energy map and degeneracies. We therefore preserve the 36-row denominator when reproducing the Eckart sum. A revised inventory could change both k and K. The common Z partition sum cancels in kK only if the two calculations use the same states, degeneracies and energy references.

## Temperature and reaction balance

```fortran
&case_i
 shift='lim1', k16_298_s=1.198045
 equilibrium='vanthoff', keq_298=0.005, dh_over_r_k=1653
 capture_cm3_s=2.4e-11, alpha=0.85, gamma=0.15
 hpald_from_alpha=1.0, hpald_from_gamma=0.0, hpce_from_gamma=0.0002
/
```

The LIM1 shape is `f(T) = exp(−8591/T + 1.027×10⁸/T³)`. Kiste sets `k(T) = 1.198045 f(T)/f(298)` and `K(T) = 0.005 exp[1653(1/298 − 1/T)]`. The slope of 1653 K comes from the earlier equilibrium expression. Both temperature curves are assumptions outside 298 K. Set `dh_over_r_k=0` to hold K fixed or `shift='constant'` to hold k fixed. Set `equilibrium='liu'` and remove `keq_298` and `dh_over_r_k` to restore the previous K curve.

To impose K, the model changes only the reverse Z redissociation coefficient for the cis pair. The forward coefficients and β redissociation stay fixed. The ODE still determines the actual Z abundance. For the rate and ratio together, the 298 K product changes from 0.0064251 to 0.0059902 s⁻¹, a decrease of 6.77%. The factor of ten larger product in the historical note is inconsistent with its two printed inputs. Even the correctly evaluated product describes flux per β only when Z is at equilibrium with β. It is not the measured or simulated bulk rate.

## Reproducing the chamber comparison

```sh
make rates MODEL=lim2-ucc
make rates MODEL=lim2-rcc
python3 -m tools.case_i --export results/work/case_i
make case-i-compare OUT=results/work JOBS=2
python3 -m tools.case_i --out results/work --check
```

The export creates fourteen complete model files. The [comparison table](../results/effects/case_i.csv) contains all seven settings, both Case II treatments and four schedules. Each row gives the input file hash, instrument errors and means, first-generation populations and integrated products. The label `previous` restores the earlier pair. `rate_only` and `equilibrium_only` change just one member of that pair. `eckart` is the full current LIM2 model. `sheet3`, `sheet4` and `constant_K` keep the updated rate and change only K. All calculations keep second-generation chemistry fixed within each comparison.

## Changes against SAPHIR and M3

[Earlier and updated models against M3 and SAPHIR](../results/reports/case_i_chamber.pdf) · [Comparison table](../results/effects/case_i.csv) · [Distances from M3](../results/effects/case_i_m3.csv)

**On 20 July with the inferred additions, the earlier pair gave smaller errors on all seven measured signals for UCC and RCC.** The OH difference was small. For UCC it was 0.36 percentage points. The larger effect was on the GC sum of MVK, MACR and ISOPOOH, at 2.00 points. With the logged amounts, the new pair gave lower GC sum error on that same day.

[![Case I conversion and OH and GC errors under the two dose assumptions](../report/figures/case_i.png)](../report/figures/case_i.pdf)

The first four rows below form a two-by-two comparison on the same UCC background. The last three retain the new rate and vary K. Shifted amounts are cumulative ppbv from the first injection to the final measurement. Z is the mean Case I concentration over all 385 observation rows. Each error is NMAE in percent at the corresponding instrument samples.

| 20 July, inferred | Mean Z, 10⁶ cm⁻³ | Case I shifts | OH | HO₂* | RO₂* | kOH | Isoprene | GC sum | ΔCO |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| Previous pair | 1.455 | 2.592 | 33.05 | 19.63 | 30.41 | 3.20 | 20.67 | 8.15 | 27.91 |
| Eckart rate only | 1.230 | 3.399 | 30.77 | 16.64 | 29.46 | 3.02 | 15.07 | 9.28 | 23.51 |
| Reported K only | 1.009 | 1.804 | 36.02 | 22.64 | 31.48 | 4.30 | 27.79 | 22.28 | 32.40 |
| Both updates | 0.894 | 2.480 | 33.41 | 20.07 | 30.56 | 3.31 | 21.60 | 10.14 | 28.56 |
| Sheet 3 K | 0.846 | 2.347 | 33.86 | 20.58 | 30.73 | 3.46 | 22.75 | 12.51 | 29.32 |
| Sheet 4 K | 0.767 | 2.131 | 34.69 | 21.40 | 31.02 | 3.75 | 24.72 | 16.43 | 30.54 |
| Constant K | 0.746 | 2.065 | 34.81 | 21.58 | 31.07 | 3.78 | 25.12 | 17.26 | 30.76 |

**Why did conversion fall?** Applying the new rate at the earlier K increases Case I shift flux by 0.807 ppbv. Applying the new K at the earlier rate removes 0.788 ppbv. Updating both cuts mean Z by 38.5% and lowers the integrated flux by 0.112 ppbv (4.31%). Case II flux changes by only −0.003 ppbv. The difference between the paired change and the sum of the two separate changes is the rate–equilibrium interaction. Neither the intrinsic rate alone nor a single equilibrium fraction determines the outcome.

### Why does the 6.77% drop in kK give a 4.31% drop in flux?

The [earlier replay](../results/effects/previous_exposure.csv) and [current peroxy budget](../results/reports/isomer_exposure.csv) separate four factors on the 385 one-minute samples from 08:35:30 to 14:59:30 UTC. For Case I, B is the β peroxy mixing ratio, Z is the reactive peroxy mixing ratio, and angle brackets denote time integration. Each integral uses the trapezoidal rule.

$$
\langle kZ\rangle =
\langle B\rangle
\frac{\langle KB\rangle}{\langle B\rangle}
\frac{\langle Z\rangle}{\langle KB\rangle}
\frac{\langle kZ\rangle}{\langle Z\rangle}.
$$

| 20 July, inferred | β exposure (ppbv s) | β-weighted K | Z / equilibrium Z | Z-weighted k (s⁻¹) | Sampled shifts (ppbv) |
|:--|--:|--:|--:|--:|--:|
| Earlier UCC | 134.859 | 0.010795 | 99.64% | 1.773 | 2.5713 |
| Updated UCC | 138.169 | 0.006469 | 99.76% | 2.759 | 2.4606 |
| Earlier RCC | 134.807 | 0.010796 | 99.63% | 1.773 | 2.5713 |
| Updated RCC | 138.113 | 0.006470 | 99.75% | 2.760 | 2.4605 |

The UCC β exposure increases by 2.45%, partly compensating for the drop in kK. The fraction of the equilibrium Z exposure changes by only 0.12 percentage points. The resulting flux falls by 4.31% on the sampled grid. The solver integrates from the first feed, 210 s earlier. It gives a slightly larger amount in both cases and the same percentage change to two decimals.

The rate-only control gives the lowest UCC OH error among the four combinations, but it pairs a rate and K from different calculations. On the nominal schedule that same control gives 30.45% GC error against 17.13% with the full update. The new pair remains the standard LIM2 input, with K flagged for a thermochemical check.

### How close are the predictions to M3?

[![The earlier UCC pair, current UCC pair and M3 with experimental measurements](../results/reports/case_i_ucc_study.png)](../results/reports/case_i_chamber.pdf)

The first three columns after the sample count are NMAEs against the measurements, in percent. To compare model curves directly, define `D(A,B) = 100 Σ|A − B| / Σ|M3|` at the same valid instrument times. The last three columns use this common denominator. Two models can have identical errors against the observations while differing from each other.

| 20 July, inferred | Pairs | M3 error | Previous UCC error | Current UCC error | D(previous, M3) | D(current, M3) | D(previous, current) |
|:--|--:|--:|--:|--:|--:|--:|--:|
| OH | 314 | 32.52 | 33.05 | 33.41 | 2.16 | 3.13 | 1.18 |
| HO₂* | 209 | 16.76 | 19.63 | 20.07 | 3.46 | 3.98 | 0.53 |
| RO₂* | 158 | 30.20 | 30.41 | 30.56 | 0.56 | 0.80 | 0.27 |
| kOH | 146 | 3.09 | 3.20 | 3.31 | 0.53 | 0.74 | 0.29 |
| Isoprene | 12 | 19.67 | 20.67 | 21.60 | 1.37 | 1.90 | 0.84 |
| GC sum | 12 | 5.36 | 8.15 | 10.14 | 2.79 | 4.84 | 2.32 |
| ΔCO | 385 | 29.12 | 27.91 | 28.56 | 2.19 | 1.39 | 1.00 |

The previous UCC curves were closer to M3 for six signals. The exception is ΔCO. The earlier RCC curves were closer to M3 for all seven signals with inferred doses. The OH curves differ from one another by only 1.18% of the M3 signal, compared with about 33% error against the observations. The GC difference is more visible. With [logged feeds](../results/reports/case_i_ucc_logged.pdf), moving away from M3 in the GC signal **improves** agreement with the data, since M3 also underpredicts it. The [RCC inferred](../results/reports/case_i_rcc_study.pdf) and [RCC logged](../results/reports/case_i_rcc_logged.pdf) plots use the same controls.

### Which feed accounts for the change?

[![Change in instrument errors by injection for the two doses and both LIM2 variants](../report/figures/case_i_windows.png)](../report/figures/case_i_windows.pdf)

The [168 interval comparisons](../results/effects/case_i_windows.csv) cover the three additions, seven signals, two LIM2 backgrounds and four schedules. A sample at the next feed belongs to the new interval. The last interval includes the final observation.

For UCC with inferred additions, the update raises OH error by **0.38, 0.33 and 0.39 points** successively. GC error changes by **−0.23, +2.33 and +2.88 points**. The first interval has slightly better GC agreement with the new pair. When weighted by each interval’s share of the absolute measurement sum, the three GC contributions are −0.05, +0.84 and +1.21 points. The last interval accounts for about 60% of the daily increase. With logged doses GC error decreases in each interval, by 1.42, 1.91 and 2.10 points. Each interval has four GC measurements and inherits oxidation products from earlier injections.

The CSV includes `obs_abs_sum` and `m3_abs_sum` for pooling the percentages with the correct weights. The former weights all three errors against observations, the latter the three direct model distances. The 20 July samples all lie within the intervals. Measurements before the first feed on other days lie outside that comparison.

### Does the result transfer?

The changes below are current minus earlier inputs. Negative error changes mean closer agreement with the measurements. The columns give percentage points except for Case I shifts in ppbv.

| Schedule | Case II | Δ shifts I | Δ OH | Δ HO₂* | Δ RO₂* | Δ kOH | Δ isoprene | Δ GC sum | Δ ΔCO |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| 18 July logged | UCC | −0.065 | +0.39 | +0.37 | −0.11 | −0.18 | −0.20 | +0.28 | +0.53 |
| 18 July logged | RCC | −0.065 | +0.45 | +0.38 | −0.10 | −0.18 | −0.22 | +0.90 | +0.53 |
| 19 July logged | UCC | −0.048 | +0.26 | +0.21 | −0.01 | +0.03 | +0.21 | +0.65 | +0.29 |
| 19 July logged | RCC | −0.048 | +0.29 | +0.22 | −0.01 | +0.04 | +0.22 | +1.08 | +0.30 |
| 20 July logged | UCC | −0.089 | +0.20 | +0.38 | +0.09 | −0.21 | −0.65 | −1.88 | +0.54 |
| 20 July logged | RCC | −0.089 | +0.23 | +0.38 | +0.09 | −0.21 | −0.66 | −1.90 | +0.55 |
| 20 July inferred | UCC | −0.112 | +0.36 | +0.44 | +0.15 | +0.11 | +0.93 | +2.00 | +0.65 |
| 20 July inferred | RCC | −0.112 | +0.42 | +0.44 | +0.15 | +0.14 | +1.03 | +2.26 | +0.65 |

In all eight comparisons, OH, HO₂* and ΔCO errors increase slightly with the new pair. GC error decreases with the logged 20 July inputs. The change in the sign of this comparison follows the sign of the starting bias. Both models predict too much product on average with inferred doses and too little with logged doses. The updated pair raises the predicted mean GC sum in both cases. Twelve GC observations provide limited evidence for choosing a chemical rate.

### Which product changes the GC signal?

The [component means](../results/effects/case_i_products.csv) use the GC sample times for each day. The instrument supplies one combined signal. The separate components below are predictions. Numbers are ppbv, with changes from the earlier UCC pair to the updated pair.

| 20 July UCC | Measured mean | Earlier sum | Updated sum | Δ MVK | Δ MACR | Δ ISOPOOH | Δ sum |
|:--|--:|--:|--:|--:|--:|--:|--:|
| Inferred | 1.577 | 1.660 | 1.698 | +0.03006 | +0.00230 | +0.00521 | +0.03757 |
| Logged | 1.577 | 1.277 | 1.307 | +0.02414 | +0.00175 | +0.00378 | +0.02967 |

**MVK accounts for 80% of the rise in the GC mean with inferred doses and 81% with logged doses.** This is consistent with the Case I β route through ISOPBO to MVK. In both comparisons the revised pair reduces conversion through the competing 1,6-H shift. The higher predicted product sum moves the model farther from the measured mean with inferred doses and closer with logged doses. The percentages describe the change in mean concentration. They cannot be applied directly to a change in NMAE, which uses the absolute error at each individual sample.
