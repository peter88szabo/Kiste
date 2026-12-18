#!/usr/bin/env python3
"""Build a cross-run chamber report and sensitivity report from archived Kiste results."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib as mpl

from kiste import ROOT, saved_inputs
from kiste_io import comparison
from kiste_report import SIGNALS, display, number, clock
from plotting.chamber import STYLE, time_panels
from plotting.bulk_rates import bulk_figure
from plotting.forcing import forcing_effects, regeneration
from plotting.report_pdf import Book
from plotting.shift_exchange import shift_exchange
from tools.forcing_trials import TRIALS

HEADERS = ["Model", *SIGNALS.values()]
STANDARD = ["mcm", "novelli_mcm", "m0", "m1", "m2", "m3", "lim1", "lim2", "lim2_rcc"]
RUNS = {"study": "Low NO and three sensitivity analyses", "leuven": "M2, M3, LIM1 and both LIM2 variants",
        "logged": "20 July with nominal doses", "tier2": "20 July with instantaneous doses",
        "assumptions": "Temperature and equilibrium controls", "day18": "18 July with intermediate mean NO",
        "day19": "19 July with high initial NO", "compare": "Low NO, mechanisms only",
        "example/run": "Standalone box without observations"}
for run, (setting,value) in TRIALS.items():
    RUNS[run] = (f"Effective HONO × {value:g}" if setting == "hono_scale"
                 else f"Feed duration {value:g} s at logged starts")


def matrix(scores, value="ratio"):
    return scores.pivot(index="model", columns="metric", values=value).reindex(columns=list(SIGNALS))


def table_rows(values, names, fmt=".3f"):
    return [[display(m), *[number(x, fmt) for x in values.loc[m]]] for m in names]


def tier2_reference(root, folder):
    """Align the author's saved reduced mechanism to exactly the same observations."""
    run = root / "tier2"
    dest = root / "reports"
    setup = saved_inputs(run)
    reference = folder/"tier2_lim2_new_branching_timeseries.csv" if folder else None
    local = dest/"python_reference.csv"
    if reference and reference.is_file():
        source = pd.read_csv(reference).rename(columns={
            "day_s": "time_s", "OH": "OH_cm3", "HO2_star": "HO2star_cm3",
            "RO2_star": "RO2star_cm3", "kOH_comparison_s-1": "kOH_s"})
        recorded = pd.read_csv(folder/"tier2_injections.csv")
        if not (np.allclose(recorded.time_s, setup.events.start_s) and
                np.allclose(recorded.amount_ppb, setup.events.amount_ppb) and (setup.events.duration_s==0).all()):
            raise ValueError("The reduced Python run requires the matching Tier-2 pulse schedule")
        aligned = pd.DataFrame({"time_s": setup.observations.time_s})
        for metric in SIGNALS:
            aligned[metric] = np.interp(aligned.time_s, source.time_s, source[metric])
        supplied = pd.read_csv(folder/"tier2_model_scores.csv")
        expected = supplied[supplied.preset == "LIM2_NEW_BRANCHING"].set_index("observable")
        actual = pd.DataFrame(comparison("reduced_python", aligned, setup.observations))
        keys = ["OH","HO2star","RO2star","kOH","ISOP","PRODUCT","CO"]
        if not np.allclose(actual.nmae, expected.loc[keys].normalized_mae, atol=1e-10, rtol=0):
            raise ValueError("The interpolated Python series does not reproduce the archived NMAE")
        aligned.to_csv(local, index=False)
        inputs = [reference, folder/"tier2_injections.csv", folder/"tier2_model_scores.csv"]
        hashes = {p.name: sha256(p.read_bytes()).hexdigest() for p in inputs}
        hashes["edf"] = setup.edf_sha256
        (dest/"python_reference.json").write_text(json.dumps(hashes,indent=2)+"\n")
    if not local.exists():
        return None
    if json.loads((dest/"python_reference.json").read_text())["edf"] != setup.edf_sha256:
        raise ValueError("Archived Python results and Kiste use different measurements")
    series = {m: pd.read_csv(run/m/"timeseries.csv").query("observed == 1")
              for m in ("lim2","tier2_branching")}
    series["reduced_python"] = pd.read_csv(local)
    rows = []
    for mode in ("all", "excluding_pulse_times"):
        obs = setup.observations
        if mode != "all":
            obs = obs[~obs.time_s.isin(setup.events.start_s)]
        for model, frame in series.items():
            rows.extend(dict(window=mode, **r) for r in comparison(model,frame,obs))
    scores = pd.DataFrame(rows)
    scores.to_csv(dest/"python_comparison.csv",index=False)
    return setup, series, scores


def joint_figures(root, reference):
    dest = root/"reports"
    signals = list(SIGNALS)+["NO_ppb"]
    delivery = all((root/n/"lim2/timeseries.csv").is_file() for n in ("tier2","logged","study"))
    if not (delivery or reference):
        return
    with mpl.rc_context(STYLE), PdfPages(dest/"comparisons.pdf") as book:
        if delivery:
            setup = saved_inputs(root/"study")
            series = {key: pd.read_csv(root/folder/"lim2/timeseries.csv")
                      for key,folder in [("lim2","study"),("logged_lim2","logged"),("pulse_lim2","tier2")]}
            time_panels(dest/"delivery","LIM2    ·    Isoprene delivery",
                        "SAPHIR   /   20 July 2016    ·    Lines mark logged starts. Tier-2 pulses use the earlier model’s anchor times.",
                        signals,list(series),setup,series,book=book)
        if reference:
            setup, series, _ = reference
            time_panels(dest/"python","Detailed and reduced kinetics",
                        "SAPHIR   /   20 July 2016    ·    Identical pulse amounts and times. Reduced Python uses the earlier branching scheme.",
                        signals,list(series),setup,series,book=book)


def chamber_report(root, scores, reference, recycling):
    """The first pages always describe the primary low-NO experiment."""
    out, study = root/"reports", root/"study"
    setup = saved_inputs(study)
    obs = setup.observations
    main = scores["study"]
    ratios, errors = matrix(main), matrix(main,"nmae")*100
    models = [m for m in STANDARD if m in ratios.index]
    a, b = ratios.loc["lim1"], ratios.loc["lim2"]
    diff = errors.loc["lim2"] - errors.loc["lim1"]
    focus = main[main.model=="lim2"].set_index("metric")
    means = pd.read_csv(study/"summary.csv").set_index("model")
    with Book(out/"chamber.pdf", "Leuven Isoprene Mechanism    /    Chamber comparison") as book:
        book.start("01    /    Main result","Isoprene oxidation at low NO",
                   f"Leuven Isoprene Mechanism (LIM) versions 1 and 2 were run against the same SAPHIR observations "
                   f"on {setup.day}. LIM2-UCC reduces normalized mean absolute error for {int((diff<0).sum())} of "
                   f"{len(diff)} measured signals relative to LIM1.")
        book.heading("Mean prediction divided by mean observation")
        book.table(HEADERS,table_rows(ratios,models),height=17)
        book.paragraph("A ratio of 1 means equal means. OH, HO₂* and RO₂* are radical signals. Product is the GC "
                       "response to MVK, MACR and ISOPOOHs. ΔCO denotes accumulated CO. NO is constrained.")
        book.heading("Normalized mean absolute error (%)")
        book.table(HEADERS, table_rows(errors,models,".1f"), height=17)
        book.paragraph("Smaller values mean closer agreement. Each column uses the valid measurement times for that "
                       "instrument. Counts, in column order, are "+", ".join(str(int(focus.at[k,"n"])) for k in SIGNALS)+".")
        book.heading("What changes between LIM1 and LIM2")
        book.paragraph(f"The OH ratio moves from {a.OH_cm3:.3f} to {b.OH_cm3:.3f}. LIM2 predicts "
                       f"{focus.at['OH_cm3','model_mean']/1.e6:.2f} × 10⁶ molecules cm⁻³ at OH sampling times compared "
                       f"with {focus.at['OH_cm3','obs_mean']/1.e6:.2f} × 10⁶ observed. Product error changes by "
                       f"{number(diff.PRODUCT_ppb,'+.2f')} percentage points. The sensitivity report separates the two isomers.")
        book.paragraph("The primary comparison uses amounts inferred from OH reactivity. The effective HONO input comes "
                       "from an earlier OH fit. Interpret the model differences with these shared assumptions in mind.")
        book.plate("02    /    Low NO", "The three isoprene additions",
                   f"Measured NO averages {obs.M_NO.mean()*1000:.1f} pptv. The {len(obs)} one-minute samples span "
                   f"{clock(obs.time_s.iloc[0])} to {clock(obs.time_s.iloc[-1])} UTC at "
                   f"{obs['T'].min():.2f}–{obs['T'].max():.2f} K. This comparison extends the models in Novelli’s Fig. S5.",
                   study/"plots/leuven.png",
                   f"The LIM2 time series correlate with OH, HO₂* and RO₂* at r = "
                   f"{focus.at['OH_cm3','correlation']:.2f}, {focus.at['HO2star_cm3','correlation']:.2f} and "
                   f"{focus.at['RO2star_cm3','correlation']:.2f}. Correlation can remain high despite a bias in the mean.")
        if (study/"plots/lim2_comparison.png").exists():
            rates = pd.read_csv(study/"lim2/reference_rates.csv").query("T_K == 298").set_index("site")
            rcc = pd.read_csv(study/"lim2_rcc/reference_rates.csv").query("T_K == 298").set_index("site")
            first, u, r = rates.loc["C1"], rates.loc["C4"], rcc.loc["C4"]
            book.plate("02    /    Low NO", "The two Case II calculations",
                       f"At 298 K both models use Case I k = {first.k16_s:.7g} s⁻¹ and Z/β = {first.Keq_Z_beta:.6g}. "
                       f"Case II uses {u.k16_s:g} s⁻¹ and {u.Keq_Z_beta:g} for UCC or {r.k16_s:g} s⁻¹ and "
                       f"{r.Keq_Z_beta:g} for RCC. Both use the same capture fractions and product yields.",
                       study/"plots/lim2_comparison.png",
                       f"OH error is {errors.loc['lim2','OH_cm3']:.2f}% for UCC, "
                       f"{errors.loc['lim2_rcc','OH_cm3']:.2f}% for RCC and {errors.loc['m3','OH_cm3']:.2f}% for M3. "
                       "The two changes in Case II are separated in the factorial analysis.")
        book.plate("03    /    Mechanisms","Original and chamber-adjusted MCM",
                   "York MCM retains the native isoprene scheme. Novelli MCM changes HPALD and PACALD photolysis "
                   "and the di-HPCARP shift. M0 removes primary isomerization, M1 uses Caltech exchange and M2 restores York exchange.",
                   study/"plots/kinetics.png",
                   "M3 raises the HPALD yield from 40% to 75% for both sites. LIM2 resolves the capture site and γ5 channel. "
                   "The same chamber constraints and doses apply to every curve.")
        pieces = pd.read_csv(study/"injection_scores.csv")
        sub = pieces[pieces.model=="lim2"].pivot(index="injection",columns="metric",values="ratio")
        def sequence(k):
            return ", ".join(f"{value:.3f}" for value in sub[k])
        book.plate("04    /    Carryover", "Agreement after each injection",
                   "Each window begins at a logged isoprene start. The next interval includes the products left from "
                   "earlier doses. The last window ends at the final EDF row.",
                   study/"plots/injections.png",
                   f"LIM2 OH ratios in injection order are {sequence('OH_cm3')}. The combined product ratios are "
                   f"{sequence('PRODUCT_ppb')}. Only {int(focus.at['PRODUCT_ppb','n'])} GC samples constrain this product signal.")
        totals = pd.read_csv(study/"formation.csv").query("model == 'lim2'").sum(numeric_only=True)
        epoxide = totals.F_HPCE_C1_ppb+totals.F_HPCE_C4_ppb
        total = sum(v for k,v in totals.items() if k.startswith("F_"))
        share = 100*epoxide/total if total else np.nan
        site = 100*totals.F_HPCE_C4_ppb/epoxide if epoxide else np.nan
        book.plate("05    /    Products", "Separate fates of the C1 and C4 families",
                   "Case I follows OH addition at C1 and Case II at C4. The standard LIM2 conditional γ5 probabilities of "
                   "0.02% and 2.5% give net HPCE yields of 0.003% and 1.25% per captured post-shift allyl.",
                   study/"plots/products.png",
                   f"Integrated HPCE formation represents {number(share)}% of tracked post-shift products. Case II supplies "
                   f"{number(site,'.2f')}% of that HPCE. HPCE has no measured time series here. Its baseline loss is dilution only.")
        if "logged" in scores and "tier2" in scores:
            loaded = matrix(scores["logged"]).loc["lim2"]
            pulse = matrix(scores["tier2"]).loc["lim2"]
            doses = " / ".join(f"{n:.3f}" for n in setup.events.amount_ppb)
            nominal = " / ".join(f"{n:.1f}" for n in setup.events.nominal_ppb)
            book.plate("06    /    Input sensitivity","Dependence on isoprene delivery",
                       f"The main LIM2 run uses inferred additions of {doses} ppbv. The log gives {nominal} ppbv. "
                       "The pulse calculation uses the inferred totals at the Tier-2 anchor times.",
                       out/"delivery.png",
                       f"The OH ratios are {b.OH_cm3:.3f} for the main case, {loaded.OH_cm3:.3f} with logged amounts and "
                       f"{pulse.OH_cm3:.3f} with pulses. The corresponding kOH ratios are {b.kOH_s:.3f}, "
                       f"{loaded.kOH_s:.3f} and {pulse.kOH_s:.3f}. kOH helps set the inferred amounts.")
        if reference:
            ref = reference[2]
            rows = ["reduced_python", "tier2_branching", "lim2"]
            def comp(section):
                v = matrix(ref[ref.window==section],"nmae")*100
                return [[label,*[number(x,".1f") for x in v.loc[k]]] for label,k in
                        zip(["Reduced Python","Tier-2 branching","LIM2"],rows)]
            book.plate("07    /    Python comparison", "From the reduced box to the MCM network",
                       "The earlier Python output and the two detailed mechanisms share instantaneous injection "
                       "amounts and times. The solid orange curve is LIM2. The gold dashed curve applies the earlier "
                       "Tier-2 branching to MCM. The blue dashed curve is the reduced Python model.",
                       out/"python.png",
                       "The original Python result was interpolated to the 385 EDF rows. The saved Python run reports "
                       "the pre-addition value at a pulse, while Kiste reports the post-addition state. The next page quantifies this difference.")
            book.start("07    /    Python comparison", "Effect of the pulse sampling convention",
                       "The original Tier-2 branching run is a reduced model. Its matching dose protocol lets us compare "
                       "the predictions. The species network, bath treatment and kinetic parameterizations also differ.")
            book.heading("NMAE (%) at all valid instrument samples")
            book.table(HEADERS,comp("all"))
            book.paragraph("The seven normalized errors recomputed for the earlier Python run match its supplied "
                           "tier2_model_scores.csv values to within 10⁻¹⁰ in fractional units.")
            book.heading("NMAE (%) after omitting the three exact pulse times")
            book.table(HEADERS,comp("excluding_pulse_times"))
            book.paragraph("Each comparison omits the same timestamps in all three series. This isolates sensitivity "
                           "to the convention at a discontinuity. It leaves all subsequent times and chemistry unchanged.")
            book.heading("What each row includes")
            book.paragraph("Reduced Python is the supplied LIM2_NEW_BRANCHING run. Tier-2 branching uses the detailed "
                           "MCM network with the earlier rounded rate anchors and yields. Both use a simplified product partition.")
            book.paragraph("LIM2 uses the current Z/β ratios and 1,6-H rates, explicit allyl capture, site-specific "
                           "HPALD and di-HPCARP formation and the V3 γ5 chemistry. Its model file is models/lim2.nml.")
            book.paragraph("The main 20 July analysis instead uses finite feeds at the logged start times. "
                           "Its first isoprene addition precedes the first observation by 210 seconds.")
        checks = [("day18","18 July"),("day19","19 July"),("logged","20 July")]
        if all(k in scores for k,_ in checks):
            book.start("08    /    Other experiments","Testing the same chemistry on three days",
                       "These supplementary comparisons use the nominal isoprene amounts and 120 s feeds on all three "
                       "days. The HONO input calibrated to the low-NO experiment and the approximate HCHO wall term "
                       "are held fixed. The primary 20 July analysis uses different doses.")
            for key,day in checks:
                setup2 = saved_inputs(root/key)
                no = setup2.observations.M_NO
                book.heading(f"{day}    /    Mean NO {no.mean()*1000:.0f} pptv    /    Model-to-measurement ratio")
                selected = [m for m in ["mcm","m1","m2","m3","lim1","lim2_rcc","lim2"]
                            if m in set(scores[key].model)]
                book.table(HEADERS, table_rows(matrix(scores[key]), selected), height=15)
            book.heading("Interpretation")
            book.paragraph("Each day has a different NO history, temperature, light and mixture of products. Between-day "
                           "differences therefore cannot be attributed to NO alone. The transfer runs use no additional "
                           "OH fit. Their pre-measurement conditions are approximate.")
            for key,day in checks[:2]:
                archive = saved_inputs(root/key)
                no = archive.observations.M_NO
                note = ("The roof log records closure at 15:16. Photolysis is switched off at 15:17:30 UTC when the "
                        "EDF closure flag reaches 0.5. The final three samples are included." if key=="day18" else
                        "NO is constrained to measurements, including the 10:20 NO addition. The first isoprene "
                        "injection starts 13.5 minutes before the first EDF row. Earlier conditions are extrapolated.")
                book.plate("08    /    Other experiments",day+" 2016 at SAPHIR",
                           f"{len(no)} one-minute rows span NO from {no.min()*1000:.0f} to {no.max()*1000:.0f} pptv. "
                           "The three nominal isoprene additions total "
                           f"{archive.events.amount_ppb.sum():.1f} ppbv.",
                           root/key/"plots/kinetics.png",note)
        book.start("09    /    Radical budget", "Estimating OH regeneration",
                   "The regeneration efficiency in Novelli et al. Eq. 2 is 1 − P / L. The primary source P "
                   "contains OH from ozone and HONO photolysis. The OH loss L equals the OH concentration "
                   "times the OH reactivity. Both terms have units of molecules cm⁻³ s⁻¹.")
        book.heading("Median efficiency at simultaneous OH and kOH observations")
        rows = []
        for key,label in (("study","20 July, inferred"),("logged","20 July, nominal"),
                          ("day18","18 July, nominal"),("day19","19 July, nominal")):
            if key not in scores:
                continue
            subset = recycling[recycling.run==key].set_index("model")
            hit = subset.loc["lim2"]
            rows.append([label, str(int(hit.n)), number(hit.proxy_median),
                         *[number(subset.at[m,"model_median"]) for m in ["novelli_mcm","m2","m3","lim1","lim2"]]])
        book.table(["Run","n","Proxy","Nov. MCM","M2","M3","LIM1","LIM2"],rows,first=.26)
        book.paragraph("The proxy uses measured OH and kOH with the same calculated primary source as each "
                       "simulation. The two 20 July rows therefore share one proxy. Model columns use simulated "
                       "OH and kOH. Only illuminated samples with positive OH and reactivity in both series enter.")
        if set(TRIALS) <= set(scores):
            book.heading("Effect of the assumed HONO concentration on 20 July")
            rows = []
            for key,scale in [("forcing/hono_0",0),("forcing/hono_50",.5),("study",1),
                              ("forcing/hono_150",1.5),("forcing/hono_200",2)]:
                sub = recycling[recycling.run==key].set_index("model")
                row = sub.loc["lim2"]
                rows.append([f"× {scale:g}", number(row.primary_cm3_s/1e6,".2f"),number(row.proxy_median),
                             number(sub.at["lim1","model_median"]),number(row.model_median)])
            book.table(["HONO","Mean P / 10⁶","Proxy","LIM1","LIM2"],rows)
            book.paragraph("Changing the shared HONO assumption changes the inferred proxy as well as both "
                           "model estimates. The effective HONO concentration used here was determined from "
                           "early OH in the previous Python model. The zero-air chamber source fit is unavailable.")
        book.heading("What the comparison can establish")
        book.paragraph("These medians depend on time selection and on the shared HONO input. They cannot "
                       "independently validate that input or reproduce a breakdown by regeneration pathway in "
                       "Fig. 7. The CSV also gives quartiles and ratios of sums for each selected run.")
        book.start("10    /    Scope","How the kinetic comparison was defined",
                   "Kiste uses the MCM v3.3.1 isoprene export with 1,944 reactions and 610 active species. "
                   "It adds switchable reactions and follows the original downstream products.")
        book.heading("Bulk 1,6-H rates in s⁻¹")
        rows = []
        for m, original in [("novelli_mcm","0.002"),("m1","0.002"),("m2","0.006"),("m3","0.006"),
                            ("lim1","0.008"),("lim2_rcc","—"),("lim2","—")]:
            row = means.loc[m]
            rows.append([display(m),original,number(row.pool_weighted_kbulk_s,".5f"),
                         number(row.mean_kbulk_ss_s,".5f"),number(row.mean_kbulk_ss_298_s,".5f")])
        book.table(["Model","Paper","Flux / pool","Stationary","At 298 K"],rows)
        book.paragraph("The paper column is from Novelli Table 2. Flux / pool sums both shift fluxes and divides by "
                       "both primary peroxy pools across the measurement window. The stationary calculation solves the "
                       "two five-species families separately and weights them by OH addition fractions. The 298 K "
                       "column uses the same bath number concentrations.")
        book.paragraph("The published bulk rates are not reproduced. These definitions, the radical bath and chamber "
                       "calibration matter. No rate was adjusted to force agreement.")
        book.heading("Kinetic assumptions")
        book.paragraph("LIM1 uses Table S8 exchange, Peeters temperature laws and 50% HPALD. LIM2 uses the "
                       "Case I Eckart sum and provisional Z/β at 298 K. The LIM1 rate shape and 1653 K equilibrium "
                       "slope are assumptions. The Case II pairs cover 280–320 K.")
        book.paragraph("LIM2 changes Z redissociation to set Z/β. It holds O₂ capture and conditional γ5 "
                       "probabilities at their 300 K values.")
        book.heading("Sources and files")
        book.paragraph("Novelli et al. (2020), doi.org/10.5194/acp-20-3333-2020, Table 2, Fig. S5 and Tables S2–S5, S8. "
                       "Peeters et al. (2014), doi.org/10.1021/jp5033146, Eqs. 3a and 3b. Kinetic sources and local "
                       "tables are listed in docs/chemistry.md. See docs/case_i.md for the Eckart calculation.")
        book.paragraph("The electronic reports contain the run settings, injection windows, model-specific time series "
                       "and per-instrument statistics. See results/README.md for the index.")
        validation = bulk_figure(root)
        if validation is not None:
            maximum = validation.difference_pct.abs().max()
            sample = validation[(validation.T_K==298) & (validation.ktr_s==.01)].iloc[0]
            book.plate("11    /    Stationary benchmark","Cross-check against the LIM1 supporting data",
                       "This controlled calculation holds the non-isomerization loss of all six peroxy isomers "
                       "equal. It tests the stationary balance against Peeters et al. (2014), SI Section S4. "
                       "The temperature-dependent SAPHIR calculation uses separate peroxy losses.",
                       out/"bulk_rates.png",
                       f"Across {len(validation)} combinations, the largest difference from SB4 is {maximum:.2f}%. "
                       f"At 298 K and 0.01 s⁻¹ loss the calculated rate is {sample.bulk_peeters_weights_s:.5f} s⁻¹, "
                       f"compared with {sample.SB4_total_s:.5f} s⁻¹ from SB4. This check is independent of chamber dosing.")


def sensitivity_report(root, forcing):
    study = root / "study"
    dest = study / "plots"
    trials = pd.read_csv(study/"sensitivity_scores.csv")
    trials = trials[trials.side == "trial"]
    models = ("lim1", "lim2")
    variants = [*models, *(["lim2_rcc"] if "lim2_rcc" in set(trials.model) else [])]
    data = {m: pd.read_csv(study/m/"sensitivity.csv") for m in variants}
    pairs = shift_exchange(root, saved_inputs(study))

    def values(model,kind,parameter):
        df = data[model]
        mask = (df.kind==kind) & (df.parameter==parameter)
        return df[mask].set_index("metric").response_pct

    def change(model, parameter):
        selected = trials[(trials.model==model)&(trials.kind=="factor")&(trials.parameter==parameter)]
        return selected.set_index("metric").delta_nmae_pp

    def rows(kind,param):
        return [[f"{display(m)}   {case}",*[number(values(m,kind,param+tag)[k],"+.3g") for k in SIGNALS]]
                for m in models for case,tag in [("I","_C1"),("II","_C4")]]

    with Book(root/"reports/sensitivity.pdf", "Leuven Isoprene Mechanism    /    Sensitivities") as book:
        book.start("01    /    Low NO", "Which reactions change the chamber fit?",
                   "The 20 July 2016 SAPHIR study varies one input at a time for LIM1 and LIM2. Case I starts "
                   "with OH addition at C1. Case II starts at C4. All other settings, including the shared HONO "
                   "input and three isoprene doses, remain unchanged within each chemical comparison.")
        book.heading("Change in the model mean (%) for a 1% faster 1,6-H shift")
        book.table(["Model and case",*SIGNALS.values()],rows("rate_1pct","k16"))
        book.heading("Change in the model mean (%) for a one-point increase in α")
        book.table(["Model and case",*SIGNALS.values()],rows("branch_1pp","alpha"))
        book.paragraph("Centered changes use half the difference between upper and lower trials divided by the "
                       "baseline. Means cover all 385 analysis times. LIM1 α is the direct HPALD fraction. "
                       "LIM2 α is the fraction captured at that site, with an equal decrease in γ.")
        book.heading("Change in NMAE (percentage points) when k₁,₆ doubles")
        book.table(["Model and case",*SIGNALS.values()],
                   [[f"{display(m)}   {case}",*[number(change(m,p)[k],"+.2f") for k in SIGNALS]]
                    for m in models for case,p in [("I","k16_C1"),("II","k16_C4")]])
        book.paragraph("Negative values indicate smaller normalized mean absolute error. These comparisons use each "
                       "instrument’s valid sampling times. They answer a different question from the changes in the means.")
        c1,c4 = change("lim2","k16_C1"),change("lim2","k16_C4")
        book.heading("Tradeoffs in LIM2")
        book.paragraph(f"Doubling the Case I shift changes OH error by {number(c1.OH_cm3,'+.2f')} points and "
                       f"the combined product error by {number(c1.PRODUCT_ppb,'+.2f')} points. The Case II changes "
                       f"are {number(c4.OH_cm3,'+.2f')} and {number(c4.PRODUCT_ppb,'+.2f')} points, respectively. "
                       "These large perturbations test the model. They do not determine an optimal rate.")
        if "lim2_rcc" in variants:
            book.start("01    /    Low NO", "How the two Case II inputs respond",
                       "All four conditions use the same measured light, NO and three inferred doses. "
                       "The two LIM2 settings differ in the Case II rate and its paired equilibrium ratio.")
            for param, text in [("k16", "the intrinsic 1,6-H rate"), ("Keq", "the Z/β ratio")]:
                book.heading("Change in error when doubling " + text + " (percentage points)")
                book.table(["Model and case", *SIGNALS.values()],
                           [[f"{display(m)}   {case}", *[number(change(m,param+site)[k],"+.2f") for k in SIGNALS]]
                            for m in variants for case,site in [("I","_C1"),("II","_C4")]])
            book.heading("Interpreting the sign")
            book.paragraph("A negative number means closer agreement with that instrument. Each change is "
                           "relative to its own model. Double the shift at fixed exchange to test consumption "
                           "of the Z isomer. Double Z/β at fixed shift to test availability through redissociation.")
            book.paragraph("UCC and RCC describe full temperature profiles. The separate comparison against "
                           "M1 to M3 and LIM1 replaces profiles without doubling them.")
        for model in variants:
            def plot(key):
                return dest / f"{model}_{key}.png"
            label = display(model)
            r1,r4 = [values(model, "factor", "k16_"+i) for i in ("C1","C4")]
            book.plate("02    /    Time evolution",f"{label} through the three injections",
                       f"Doubling the Case I shift changes the full-window OH mean by {number(r1.OH_cm3,'+.2f')}%. "
                       f"Doubling the Case II shift changes it by {number(r4.OH_cm3,'+.2f')}%. "
                       "Circles show the observed signals. Case I HPALD is a prediction.",
                       plot("hshift_traces"),"The two trials start from the same model. Each changes the intrinsic "
                       "shift rate per Z-δ peroxy, without directly changing the Z/β equilibrium or capture branching.")
            book.pair("03    /    Local response",f"{label} product responses by isomer",
                      "The top panel varies the intrinsic shift rate by ±1%. The lower panel varies α by ±0.01 "
                      "with a compensating change in γ. Both plots use the centered response in percent.",
                      plot("hshift"), plot("branching"),
                      "Each pair of bars refers to separate Case I and Case II trials. The four major ISOPOOH "
                      "isomers and the 3,4 isomer are shown individually.")
            book.plate("04    /    Products",f"{label} and later oxidation products",
                       "The matrix follows the earlier Tier-2 product analysis on the detailed MCM network. "
                       "Each reaction group is doubled separately. The two branching columns increase α by 0.10.",
                       plot("product_sensitivity"),
                       "Red indicates a larger model mean and blue a smaller mean. These are concentration "
                       "changes, independent of the direction of any experimental bias.")
            book.plate("05    /    Instrument sampling",f"{label} errors against the measurements",
                       "The colors show the change in normalized mean absolute error at the observed times. "
                       "The scale is in percentage points. Blue means the fit improves.",
                       plot("fit"),
                       "Changes in the equilibrium ratio and the intrinsic shift rate can have similar effects. "
                       "A better fit for one parameter therefore does not identify that parameter uniquely.")
        g = data["lim2"]
        gamma = g[g.kind.str.startswith("gamma5_")]
        figure = gamma[(gamma.kind=="gamma5_figure_estimate") & (gamma.metric=="HPCE1_ppt")].iloc[0]
        worst = trials[(trials.model=="lim2") & trials.kind.str.startswith("gamma5_") &
                       (trials.metric=="OH_cm3")].delta_nmae_pp.abs().max()
        book.pair("06    /    LIM2 branching", "Separating capture from γ5 formation",
                  "The α fraction controls access to the HPALD route. Conditional γ5 probabilities apply to "
                  "the remaining γ capture. The default 0.02% for Case I is the V3 text value.",
                  dest/"lim2_yields.png",dest/"lim2_gamma5.png",
                  f"The 0.25% figure reading multiplies the Case I HPCE mean by {figure.high_mean/figure.baseline_mean:.2f}. "
                  f"Across the γ5 alternatives, OH error changes by at most {worst:.4f} percentage points.")
        if (root/"assumptions/summary.csv").exists():
            checks = pd.read_csv(root/"assumptions/summary.csv").set_index("model")
            changes = 100*(checks/checks.loc["lim2"]-1)
            book.plate("07    /    Temperature","LIM2 temperature and exchange assumptions",
                       "These tests hold one intrinsic 1,6-H rate at its 298 K value or retain the York Z/β "
                       "equilibria. All other LIM2 inputs are unchanged.",
                       root/"assumptions/plots/products.png",
                       f"Holding the Case I rate constant changes OH by {number(changes.at['constant_c1','mean_OH_cm3'],'+.2f')}% "
                       f"and HPALD I by {number(changes.at['constant_c1','mean_HPALD1_ppb'],'+.2f')}%. "
                       f"Keeping York ratios changes OH by {number(changes.at['native_ratio','mean_OH_cm3'],'+.2f')}%.")
        book.pair("08    /    Chamber assumptions", "A common formaldehyde wall source",
                  "Wall production scales with the NO₂ photolysis frequency. The five source strengths are "
                  "independent scenarios. HONO stays fixed in every scenario.",
                  dest/"lim1_wall.png",dest/"lim2_wall.png",
                  "The chamber-specific zero-air fit is unavailable. The sensitivity tables, perturbation traces and "
                  "paired scores are linked in the electronic study report.")
        gaps = pairs.query("model == 'lim2' and metric == 'OH_cm3'").set_index("site")
        book.plate("09    /    Distinguishing mechanisms", "Can OH distinguish the rate from the equilibrium?",
                   "The 1,6-H flux depends on both the intrinsic rate and the available Z-δ peroxy population. "
                   "Doubling either the rate or the equilibrium ratio gives very similar responses throughout "
                   "the experiment. The two curves in each panel nearly overlap.",
                   root/"reports/shift_exchange.png",
                   f"At {gaps.at['C1','n']} OH sampling times the RMS gap between trials is "
                   f"{gaps.at['C1','mismatch_pct']:.2f}% of the response to doubling the rate in Case I and "
                   f"{gaps.at['C4','mismatch_pct']:.2f}% in Case II. Independent constraints on exchange matter here.")
        book.start("09    /    Distinguishing mechanisms", "How different are the two responses?",
                   "Each entry measures the RMS difference between the two perturbation traces, expressed as a "
                   "percentage of the RMS change produced by doubling the shift rate. Each column uses the valid "
                   "times for that instrument. Zero indicates identical responses.")
        gap = pairs.pivot(index=["model","site"],columns="metric",values="mismatch_pct")
        book.heading("Response mismatch (%)")
        book.table(["Model and case",*SIGNALS.values()],
                   [[f"{display(m)}   {case}",*[number(gap.at[(m,key),metric],".2f") for metric in SIGNALS]]
                    for m in models for case,key in [("I","C1"),("II","C4")]])
        book.paragraph("The baseline is subtracted from each trial before comparing the two vectors. A close match "
                       "for this pair of finite changes does not prove that the parameters are interchangeable "
                       "at other temperatures, NO levels or perturbation sizes.")
        if (root/"convergence_gamma5.csv").is_file():
            checks = pd.read_csv(root/"convergence_gamma5.csv")
            book.heading("Numerical check of the γ5 contrasts")
            book.paragraph("For each choice of forcing interval, the two alternatives and the V3 text baseline "
                           "were integrated under identical numerical settings. The 2 s calculation also tightens "
                           "the relative and absolute solver tolerances by a factor of ten.")
            rows = []
            for name, label in [("lim2_fig3","Fig. 3, Case I"), ("lim2_no_hpce","γ5 off, both cases")]:
                for step in (10,2):
                    test = checks[(checks.model==name) & (checks.step_s==step)].set_index("metric")
                    rows.append([label, f"{step} s", number(test.at["OH_cm3","response_pct"],"+.6f"),
                                 number(test.at["OH_cm3","delta_nmae_pp"],"+.6f"),
                                 number(test.at["HPCE1_ppt","trial_mean"],".5f"),
                                 number(test.at["HPCE4_ppt","trial_mean"],".3f")])
            book.table(["Variant","Step","OH (%)","Δ error (pp)","HPCE I","HPCE II"],rows,first=.26)
            book.paragraph("OH (%) is the change in the model mean. The error change is the difference in OH NMAE "
                           "in percentage points. HPCE means are in pptv. The small effects on OH persist with the "
                           "finer numerical settings. The experiment has no direct HPCE observations.")
        book.heading("Data for further analysis")
        book.paragraph("The two sensitivity_timeseries.csv files contain the individual perturbation traces. "
                       "See reports/shift_exchange.csv for the RMS responses and their cosine similarity. "
                       "Each model and case has its own baseline and each signal retains its own units.")
        if forcing is not None:
            oh = forcing[(forcing.metric=="OH_cm3") & (forcing.model=="lim2")]
            duration = oh[oh.scan=="duration_s"].ratio
            hono = oh[oh.scan=="hono_scale"].ratio
            book.plate("10    /    Chamber inputs","Holding the amount of isoprene fixed",
                       "The left column changes only effective HONO. The right changes the common feed duration. "
                       "Each trial keeps the inferred amounts and the three logged start times. The reference "
                       "concentration is 3.139 × 10⁹ molecules cm⁻³ and the reference duration is 120 s.",
                       root/"reports/forcing_sensitivity.png",
                       f"The ratio of LIM2 mean OH to measured OH ranges from {hono.min():.3f} to {hono.max():.3f} "
                       f"across HONO levels and {duration.min():.3f} to {duration.max():.3f} across feed durations. "
                       "The HONO multipliers explore assumptions without selecting a new fit.")
            book.start("10    /    Chamber inputs", "Sensitivity of the LIM2 chamber comparison",
                       "The values below are ratios of modelled and observed means at each instrument’s valid times. "
                       "The common effective HONO and 120 s feed are the same baseline in both tables.")
            for key,title in [("hono_scale","Effective HONO across five scenarios"),
                              ("duration_s","Duration of each isoprene addition")]:
                part = forcing[(forcing.model=="lim2") & (forcing.scan==key)]
                table = part.pivot(index="value", columns="metric", values="ratio")
                book.heading(title)
                book.table(["Input",*SIGNALS.values()],
                           [[f"× {v:g}" if key=="hono_scale" else f"{v:g} s",
                             *[number(table.at[v,k]) for k in SIGNALS]] for v in table.index])
            book.heading("A smaller mean bias can hide residual error")
            high = oh[(oh.scan=="hono_scale") & (oh.value==2)].iloc[0]
            book.paragraph(f"At twice the effective HONO the OH ratio reaches {high.ratio:.3f}. The normalized "
                           f"mean absolute OH error remains {100*high.nmae:.1f}%. A higher primary source can "
                           "compensate for other missing processes in a mean concentration.")
            book.paragraph("The 0 s case leaves the start times at their logged values. The separate comparison "
                           "to the reduced Python run places pulses at its estimated anchor times. The input file "
                           "for each trial records the exact schedule and HONO concentration.")


def reports(root, folder=None):
    out = root/"reports"
    out.mkdir(exist_ok=True,parents=True)
    scores = {run: pd.read_csv(root/run/"scores.csv") for run in RUNS if (root/run/"scores.csv").is_file()}
    if not (root/"study/sensitivity_scores.csv").is_file() or "study" not in scores:
        raise ValueError("Run make campaign first, or prepare the standard study with MODEL='lim1 lim2'.")
    settings = json.loads((root/"study/manifest.json").read_text())
    if not {"lim1","lim2"} <= set(settings["studies"]) or not set(STANDARD) <= set(settings["models"]):
        raise ValueError("The combined report requires the standard model comparison and both LIM studies.")
    # Do not silently combine results from modified model files.
    for run in scores:
        other = json.loads((root/run/"manifest.json").read_text())
        for model in other["models"].keys() & settings["models"].keys():
            if other["models"][model] != settings["models"][model]:
                raise ValueError(f"{run} and study use different versions of {model}. Rerun make campaign.")
        if run not in ("day18","day19") and other["edf_sha256"] != settings["edf_sha256"]:
            raise ValueError(f"{run} and study use different observation files.")
    joined = pd.concat([table.assign(run=run) for run,table in scores.items()],ignore_index=True)
    joined.to_csv(out/"all_scores.csv",index=False)
    ref = tier2_reference(root,folder) if "tier2" in scores else None
    with mpl.rc_context(STYLE):
        joint_figures(root,ref)
        forcing = forcing_effects(root,scores)
        recycling = regeneration(root,scores)
        chamber_report(root,scores,ref,recycling)
        sensitivity_report(root,forcing)
    introduction = ("Start with the [chamber comparison](reports/chamber.pdf) and the [sensitivity report](reports/sensitivity.pdf). "
                    "The main SAPHIR experiment was on 20 July 2016.")
    if "day18" in scores and "day19" in scores:
        introduction += " The reports for 18 and 19 July use nominal doses and the same effective HONO."
    lines = ["# Kiste chamber results", "", introduction,
             "", "## Individual runs", "",
             "Each HTML report embeds its figures. The Markdown version links to the vector figures and raw tables.", "",
             "| Run | Report | Text | Plots |", "|:--|:--|:--|:--|"]
    for name,title in RUNS.items():
        if (root/name/"report.html").exists():
            lines.append(f"| {title} | [HTML]({name}/report.html) | [Markdown]({name}/report.md) | [PDF]({name}/figures.pdf) |")
    lines += ["","## Numerical results","", "* [Scores for all measured runs](reports/all_scores.csv)",
              "* [Gross product formation](study/formation.csv)", "* [Injection windows](study/injection_scores.csv)",
              "* [LIM1 sensitivity](study/lim1/sensitivity.csv)", "* [LIM2-UCC sensitivity](study/lim2/sensitivity.csv)",
              "* [LIM2-RCC sensitivity](study/lim2_rcc/sensitivity.csv)",
              "* [Sensitivity errors against measurements](study/sensitivity_scores.csv)",
              "* [OH regeneration diagnostic](reports/oh_regeneration.csv)",
              "* [Shift and equilibrium response traces](reports/shift_exchange.pdf) and [paired differences](reports/shift_exchange.csv)"]
    if (out/"case_i_chamber.pdf").exists():
        lines += ["* [Earlier and revised Case I versus the observations and M3](reports/case_i_chamber.pdf)",
                  "* [Case I controls](effects/case_i.csv), [direct differences from M3](effects/case_i_m3.csv) "
                  "and [changes by injection](effects/case_i_windows.csv)",
                  "* [GC components](effects/case_i_products.csv) and [earlier β and Z exposures](effects/previous_exposure.csv)"]
    if (root/"effects/previous_grid.csv").exists() and (root/"effects/chamber_grid.csv").exists():
        lines += ["* [Chamber input grid](effects/chamber_grid.csv) and [earlier Case I grid](effects/previous_grid.csv)"]
    if (out/"m3_diagnostics.pdf").exists():
        lines += ["* [Changing the Case II pair within M3](reports/m3_diagnostics.pdf)"]
    if forcing is not None:
        lines += ["* [HONO and feed duration scans](reports/forcing_sensitivity.pdf) and [scores](reports/forcing_sensitivity.csv)"]
    if (root/"bulk_rates.csv").exists():
        lines += ["* [Stationary bulk rates](bulk_rates.csv), [LIM1 comparison to SB4](reports/lim1_sb4.csv) and [figure](reports/bulk_rates.pdf)"]
    if (root/"convergence_gamma5.csv").exists():
        lines += ["* [Numerical convergence](convergence.csv) and [paired γ5 check](convergence_gamma5.csv)"]
    if ref:
        lines += ["* [Earlier Python comparison](reports/python_comparison.csv)",
                  "* [Earlier Python reference at EDF times](reports/python_reference.csv)"]
    (root/"README.md").write_text("\n".join(lines)+"\n")
    print("Reports written to",out)


if __name__ == "__main__":
    default = (ROOT/"../../../Isoprene-RenormGroup/codes/Tier-2_updated/Isoprene_Tier-2_Python").resolve()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=ROOT/"results")
    parser.add_argument("--tier2",type=Path,default=default,help="Folder with earlier Python time series and scores")
    args = parser.parse_args()
    reports(args.out,args.tier2)
