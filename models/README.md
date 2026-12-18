# Kiste model files

LIM means **Leuven Isoprene Mechanism**. Select one file per mechanism. Each is a complete Fortran namelist. Changing any of these files leaves the executable unchanged.

```sh
make -j4
make list
make rates MODEL=lim2-ucc
make rates MODEL=lim2-rcc
make lim2-compare OUT=results/work JOBS=3
make run MODEL=mcm
make run MODEL=m3
make study
```

`make rates` prints a CSV at eight reference temperatures without needing the chamber data. The command `build/kiste models/lim2.nml` does the same. For a side-by-side comparison, use `make compare` or pass several names to `kiste.py --models`.

## Which file to use

Both LIM2 presets use the [seven-path Case I Eckart result](../docs/case_i.md), **1.198045 s⁻¹** and the provisional reported **Z/β = 0.005** at 298 K. The UCC and RCC labels apply to Case II. `shift='lim1'` supplies only the temperature shape in Case I. The equilibrium slope of 1653 K is also an assumption. Inspect the anchors and slopes in `&case_i`.

**[lim2-ucc.nml](lim2-ucc.nml)** is the recommended model. **[lim2-rcc.nml](lim2-rcc.nml)** is the alternative using the restricted calculation. They differ in the Case II shift and its paired equilibrium. The short selector `lim2` and the older `lim2_ucc` point to `lim2-ucc`. The selector `lim2_rcc` points to `lim2-rcc`. The standard output directories retain `lim2/` and `lim2_rcc/`. A custom command uses the selected filename unchanged. The distribution contains 20 distinct presets and three alias names.

Up to revision `009c04c`, `lim2` selected RCC. To reproduce the earlier RCC chemistry with the previous Case I pair, run `python3 -m tools.case_i --export results/work/case_i` followed by `make run MODEL=results/work/case_i/lim2-rcc_previous.nml OUT=results/work/rcc`. Select `lim2-ucc_previous.nml` for the earlier UCC chemistry. Both current presets use the updated Case I inputs. To edit a scenario independently, copy the file with `cp models/lim2-ucc.nml models/trial.nml` and edit the copy. The aliases in a Git checkout are symbolic links.

The first pair of numbers in the table gives the intrinsic 1,6-H rate in s⁻¹ at 298 K for **Case I, 1-OH, C1** and **Case II, 4-OH, C4**. HPALD fractions apply per shifted radical in each family. The values are evaluated at exactly 298 K. Small differences from rounded values in [Novelli et al. (2020), Table 2](https://acp.copernicus.org/articles/20/3333/2020/) reflect the temperature equations in the supplement.

| File | 1,6-H at 298 K, I / II | HPALD, I / II | Purpose |
|---|---:|---:|---|
| [mcm.nml](mcm.nml) | 0.1075 / 1.1777 | 0.50 / 0.50 | York MCM v3.3.1 isoprene kinetics with the common chamber forcing |
| [novelli_mcm.nml](novelli_mcm.nml) | 0.1075 / 1.1777 | 0.50 / 0.50 | Paper MCM reference with chamber HPALD and PACALD photolysis and revised di-HPCARP loss |
| [m0.nml](m0.nml) | 0 / 0 | — | Table S2 direct peroxy formation with the printed fractions |
| [m1.nml](m1.nml) | 0.3633 / 3.5383 | 0.40 / 0.40 | Table S3 Caltech O₂ exchange and H shifts on the MCM network |
| [m2.nml](m2.nml) | 0.3633 / 3.5383 | 0.40 / 0.40 | Table S4 York O₂ exchange and Caltech shifts |
| [m3.nml](m3.nml) | 0.3633 / 3.5383 | 0.75 / 0.75 | Table S5 M2 with more HPALD |
| [m3_case2_ucc.nml](m3_case2_ucc.nml) | 0.3633 / 9.37 | 0.75 / 0.75 | Diagnostic with only the UCC Case II shift and equilibrium added to M3 |
| [m3_case2_rcc.nml](m3_case2_rcc.nml) | 0.3633 / 6.12 | 0.75 / 0.75 | Same diagnostic with the RCC Case II pair |
| [lim1.nml](lim1.nml) | 0.5208 / 5.7279 | 0.50 / 0.50 | Leuven Isoprene Mechanism 1, Fig. S5 and Table S8 exchange with Peeters et al. (2014) Eqs. 3a and 3b |
| [caltech.nml](caltech.nml) | 0.40 / 3.60 | 0.40 / 0.40 | Caltech using the rounded 298 K anchors in the supplied Tier-2 presets |
| [tier2_branching.nml](tier2_branching.nml) | 0.50 / 5.80 | 0.85 / 0.50 | Earlier Python branching and rounded shift anchors on the detailed network, with York exchange divided by five |
| [lim2_shift.nml](lim2_shift.nml) | 1.198045 / 9.37 | 0.50 / 0.50 | Change first-generation Z/β equilibrium and 1,6-H rates together |
| [lim2_no_hpce.nml](lim2_no_hpce.nml) | 1.198045 / 9.37 | 0.85 / 0.50 | Add allyl capture and LIM2 α/γ capture, route all γ to di-HPCARP |
| **[lim2-ucc.nml](lim2-ucc.nml)** | **1.198045 / 9.37** | **0.85 / 0.50** | **Leuven Isoprene Mechanism 2, Case II UCCSD(T) with Z/β = 0.00972. Uses the V3 γ5 text values** |
| [lim2-rcc.nml](lim2-rcc.nml) | 1.198045 / 6.12 | 0.85 / 0.50 | Alternative RCCSD(T) Case II pair with Z/β = 0.00985. Same Case I chemistry and second-generation yields |
| [lim2_fig3.nml](lim2_fig3.nml) | 1.198045 / 9.37 | 0.85 / 0.50 | Sensitivity to an approximate reading of V3 Fig. 3, 0.25% of γ in Case I |
| [m0_normalized.nml](m0_normalized.nml) | 0 / 0 | — | Renormalize the four S2 fractions to 0.916. The printed sum of 0.920 plus 0.084 of minor pathways gives 1.004 |
| [constant_c1.nml](constant_c1.nml) | 1.198045 / 9.37 | 0.85 / 0.50 | Hold the Case I rate at 1.198045 s⁻¹ through the experiment |
| [constant_c4.nml](constant_c4.nml) | 1.198045 / 9.37 | 0.85 / 0.50 | Hold the Case II rate at 9.37 s⁻¹ and keep UCC equilibrium |
| [native_ratio.nml](native_ratio.nml) | 1.198045 / 9.37 | 0.85 / 0.50 | Retain both York Z/β equilibrium ratios with the LIM2 shifts and capture |

For an incremental comparison use `novelli_mcm → lim2_shift → lim2_no_hpce → lim2`. To isolate changes in individual parameters, start with `lim2` and use the sensitivity output. The [default comparison](../config/novelli.yaml) runs 15 models. The two M3 Case II controls have a separate target, `make m3-compare`. Run `make controls` for the last three alongside `lim2`.

For a complete decomposition of changes from LIM1, M1, M2, M3, Caltech, MCM or the Tier-2 models, see [Why the mechanisms differ](../docs/lim2_effects.md). Each [diagnostic input](../results/effects/models.zip) is a complete namelist. The reference capture step translates an older direct product split into an explicit reaction with the same net yield. Its inferred site fractions have no status as independent measurements.

### Which generation is changing?

In LIM1, `alpha` is the direct HPALD fraction and `gamma` feeds di-HPCARP. In LIM2 the shift forms a distinct hydroperoxy allyl. The α and γ capture fractions act on that allyl. Product yields within those branches are another input. The first generation uses the Z-δ peroxy species CISOPAO2 (Case I) and CISOPCO2 (Case II).

The main file uses `hpce_from_gamma=0.0002` for Case I. Of 1 million Case I captures, 850,000 go to HPALD, 149,970 to di-HPCARP and 30 to HPCE. In Case II the corresponding counts are 500,000, 487,500 and 12,500. Combining cases requires the two integrated fluxes. The chamber controls the relative size of those fluxes.

## Change a parameter

```sh
cp models/lim2.nml models/trial.nml
# Edit models/trial.nml in a text editor, then inspect both cases.
make rates MODEL=trial
make run MODEL=trial OUT=results/trial
```

Each case has independent parameters. The following example changes only Case I, leaving γ implied by α.

```fortran
&case_i
 shift='lim1', k16_298_s=0.90
 equilibrium='vanthoff', keq_298=0.005, dh_over_r_k=1653
 capture_cm3_s=2.4e-11, alpha=0.80
 hpald_from_alpha=1.0, hpald_from_gamma=0.0, hpce_from_gamma=0.0002
 hpald_j_scale=1.0, hpald_oh_scale=1.0, hpce_loss_s=0.0
/
```

Retain `&mechanism` and `&case_ii` in the file. The section order is mechanism, I, II. Numbers for probabilities are **fractions**, so 0.02% is `0.0002`.

| Input | Meaning |
|---|---|
| `pathway` | `mcm` uses native channels, `m0` removes isomerization, `branches` maps a shift directly to HPALD or di-HPCARP, `resolved` creates an explicit allyl followed by O₂ capture |
| `exchange` | `mcm`, `lim1` or `caltech` selects first-generation addition and redissociation. `mcm_div5` is the legacy Tier-2 exchange option |
| `hpcarp`, `photolysis` | Each takes `mcm` or `novelli` for the aldehyde H shift or HPALD/PACALD photolysis |
| `shift` | `lim1`, `mcm`, `caltech`, `rcc` or `ucc` chooses the temperature dependence. `constant` uses the same rate at every T |
| `k16_298_s` | Optional reference rate in s⁻¹. The selected shape is multiplied by the requested value divided by its 298 K value. Required for `constant`. Zero disables that shift |
| `equilibrium` | `native` keeps the selected exchange, `vanthoff` uses the explicit ratio and slope below, `liu` reproduces the older Case I ratio, `rcc` and `ucc` set Case II Z/β. The two SI profiles cover 280–320 K. Use `lim1` or `caltech` to preserve the corresponding Z/β equations while changing the other exchange rates |
| `keq_298` | Positive [Z]/[β] at 298 K for `equilibrium='vanthoff'`. Both arms accept this option |
| `dh_over_r_k` | ΔH/R in K for β → Z. The ratio is `keq_298 × exp[dh_over_r_k × (1/298 − 1/T)]`. Choose zero to hold the ratio constant. Supply both inputs only for `vanthoff` |
| `capture_cm3_s` | Total post-shift allyl + O₂ coefficient in cm³ molecule⁻¹ s⁻¹ |
| `alpha`, `gamma` | Site fractions. Supply either one or both summing to one |
| `hpald_from_alpha` | Fraction of α capture forming δ-HPALD + HO₂. The residual goes to a separately tracked unassigned product |
| `hpald_from_gamma` | Optional fraction of γ capture forming δ-HPALD + HO₂ |
| `hpce_from_gamma` | Fraction of γ capture forming HPCE + OH. All remaining γ forms di-HPCARP |
| `hpald_j_scale`, `hpald_oh_scale` | Multiply the two HPALD photolysis channels or the three OH reactions of this isomer |
| `hpce_loss_s` | Optional first-order HPCE loss in s⁻¹ in addition to dilution. No products are assumed |

### Direct partial rates

For a resolved case, replace `hpald_from_alpha` with `hpald_alpha_cm3_s` or replace `hpce_from_gamma` with `hpce_cm3_s`. Each partial coefficient multiplies the **total allyl concentration and [O₂]**. The α and γ capture budgets limit these coefficients. The reader converts them to branch fractions once. It rejects a fraction and its corresponding partial rate supplied together.

| Case | Total capture | α-derived HPALD | γ5 HPCE | Remaining di-HPCARP |
|---|---:|---:|---:|---:|
| I | 2.4e-11 | 2.04e-11 | 7.2e-16 | 3.59928e-12 |
| II | 1.3e-11 | 6.5e-12 | 1.625e-13 | 6.3375e-12 |

All four columns have units of cm³ molecule⁻¹ s⁻¹. The thermalized γ route includes a further rapid O₂ addition. These are effective capture coefficients for net product formation. They do not resolve individual excited intermediates.

The V3 conditional yields are held at their 300 K, 760 Torr values throughout the chamber calculation. HPCE has no measured trace in the supplied EDF. The [chemistry notes](../docs/chemistry.md) give the sources and temperature assumptions.
