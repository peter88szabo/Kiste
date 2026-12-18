"""Generate the LaTeX table rows and the comparison plots from public summaries.

The prose interprets the archived experiment. The checks below deliberately
fail for a changed study design, so a new paper cannot silently reuse it.
No chamber time series, previously fitted inputs or solver are read here.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "report"
RESULTS = ROOT / "results"
METRICS = ["OH_cm3", "HO2star_cm3", "RO2star_cm3", "kOH_s", "ISOP_ppb", "PRODUCT_ppb", "CO_delta_ppb"]
LABELS = [r"OH", r"\ho", r"\ro", r"\koh", "Isoprene", "Product sum", r"\dco"]
MODELS = ["mcm", "novelli_mcm", "m0", "m1", "m2", "m3", "lim1", "lim2", "lim2_rcc"]
NAMES = dict(zip(MODELS, ["York MCM", "Novelli MCM", "M0", "M1", "M2", "M3", "LIM1", "LIM2-UCC", "LIM2-RCC"]))
NAMES.update(caltech="Tier-2 Caltech", tier2_branching="Tier-2 split", lim2_shift="LIM2 shifts",
             lim2_no_hpce="LIM2 without HPCE", lim2_fig3="LIM2 Fig.~3", m0_normalized="M0 normalized",
             reduced_python="Reduced Python", constant_c1="Fixed I", constant_c4="Fixed II",
             native_ratio=r"York $K$")


def row(*values):
    return " & ".join(str(x) for x in values) + r" \\"


def signed(value, places=2):
    if abs(value) < .5 * 10**(-places):
        return f"{0:.{places}f}"
    return "$" + format(value, f"+.{places}f") + "$"


def table(name, rows):
    return "\\newcommand{\\" + name + "Rows}{%\n  " + "\n  ".join(rows) + "\n}\n"


def numbers(label, values, fmt=".3f", factor=1):
    return row(label, *(format(v * factor, fmt) for v in values))


def changes(label, values):
    return row(label, *(signed(v) for v in values))


def metric_matrix(frame, key, index="model"):
    return frame.pivot(index=index, columns="metric", values=key)[METRICS]


def m3_tables(root, base, lookup, add):
    """Direct M3 controls and the matched, resolved intermediates on 20 July."""
    from tools.m3_diagnostic import ERRORS, PAIRED
    inputs = root/"effects"
    direct = pd.read_csv(inputs/"m3_direct.csv").set_index(["run","model"]).sort_index()
    intervals = pd.read_csv(inputs/"m3_windows.csv").set_index(
        ["run","model","metric","injection"]).sort_index()
    def hybrid(*flags):
        return base.loc[lookup["lim2-ucc","m3",frozenset(flags)]]

    stages = [
        ("M3", base.loc["m3"]),
        (r"II $\kshift$ only", hybrid("shift_II")),
        ("II pair (UCC)", direct.loc["study","m3_case2_ucc"]),
        (r"Add I $\kshift$", hybrid("shift","equilibrium_II")),
        ("Add I $K$", hybrid("shift","equilibrium")),
        (r"Add $\alpha/\gamma$", hybrid("shift","equilibrium","partition")),
        (r"Add \gfive", base.loc["lim2-ucc"])]
    add("MthreeStages", (numbers(label, vals[ERRORS], ".2f") for label,vals in stages))
    labels = [("day18","18 log"),("day19","19 log"),("logged","20 log"),("study","20 inferred")]
    add("MthreeTransfer", (changes(name+" "+model[-3:].upper(),
                                   direct.loc[run,model][ERRORS] - direct.loc[run,"m3"][ERRORS])
                           for run,name in labels for model in PAIRED))
    order = [("m3","M3"),("m3_case2_rcc","M3 + RCC II"),("m3_case2_ucc","M3 + UCC II"),
             ("lim2-rcc","LIM2-RCC"),("lim2-ucc","LIM2-UCC")]
    add("MthreeWindows", (numbers(label, [100*intervals.loc["study",model,key,i].nmae
                                         for key in ("OH_cm3","PRODUCT_ppb") for i in [1,2,3]],".2f")
                          for model,label in order))
    add("MthreeFlux", (numbers(label, [direct.at[("study",model),"mean_OH"]/1.e6,
                                      *direct.loc["study",model][["F16_I","F16_II","F_HPALD","F_DHP"]]])
                       for model,label in order))


def case_i_tables(root, figures, add):
    """Paired Case I responses from both Case II treatments and all schedules."""
    from tools.case_i import LABELS as settings, read, verify
    from tools.effect_design import TARGETS
    verify(root)
    data = read(root)
    controls = []
    for case, label in settings.items():
        a, b = [data.loc["study", target, case] for target in TARGETS]
        controls.append(row(label, f"{a.Z_I/1.e6:.3f}", f"{a.F16_I:.3f}", f"{a.F_HPALD:.3f}",
                            *(f"{v[key]:.2f}" for v in (a,b) for key in ("err_OH","err_products"))))
    add("CaseIControls", controls)
    transfers = []
    for run, label in [("day18","18 log"),("day19","19 log"),("logged","20 log"),("study","20 inferred")]:
        for j, target in enumerate(TARGETS):
            pair = data.loc[run,target].drop(columns="sha256")
            change = pair.loc["eckart"]-pair.loc["previous"]
            transfers.append(row(label if j==0 else "", target[-3:].upper(), signed(change.F16_I, 3),
                                 *(signed(change[k]) for k in ("err_OH","err_HO2","err_products","err_CO"))))
    add("CaseIDays", transfers)
    dist = pd.read_csv(root/"effects/case_i_m3.csv").set_index(["run", "target", "metric"]).sort_index()
    ucc = dist.loc["study","lim2-ucc"].loc[METRICS]
    add("CaseIMthree", (numbers(label, ucc.loc[k, ["m3_error_pct","previous_error_pct","eckart_error_pct",
                              "previous_to_m3_pct","eckart_to_m3_pct","update_over_m3_pct"]], ".2f")
                           for k,label in zip(METRICS,LABELS)))
    windows = pd.read_csv(root/"effects/case_i_windows.csv").set_index(
        ["run", "target", "metric", "injection"]).sort_index()
    short = []
    for metric, label in [("OH_cm3", "OH"), ("PRODUCT_ppb", "GC sum")]:
        for n in range(1, 4):
            w = windows.loc["study", "lim2-ucc", metric, n]
            short.append(row(label if n == 1 else "", n, int(w.n),
                             *(f"{w[k]:.2f}" for k in ("m3_error_pct", "previous_error_pct",
                               "eckart_error_pct", "previous_to_m3_pct", "eckart_to_m3_pct"))))
    add("CaseIWindows", short)
    if figures is not None:
        from tools.effect_figures import case_i, case_i_windows
        case_i(figures, data)
        case_i_windows(figures, windows)


def effect_assets(root, figures, add):
    """Match the factor design to the mechanisms in the standard study."""
    from tools.chamber_grid import previous_grid
    from tools.effect_analysis import MODELS as selectors, OUTPUTS, load
    from tools.effect_design import REFERENCES, TARGETS, design, groups

    runs = load(root)
    files, lookup = design()
    ucc, rcc = TARGETS
    f = root/"effects"
    base = runs.loc[10, "koh"]
    nominal = runs.loc[10, "logged"]
    e = pd.read_csv(f/"effects.csv")
    avg = e.query("dose=='koh' and order in ['average','initial','complete']")
    both = avg.query("case=='both'").set_index(["target","reference","component"]).sort_index()
    split = avg.query("case!='both'").set_index(["target","reference","component","case"]).sort_index()
    controls = pd.read_csv(f/"controls.csv").query("dose=='koh'").set_index(["target","reference","test"]).sort_index()
    interactions = pd.read_csv(f/"interactions.csv").query("dose=='koh'").set_index(["target","reference","setting"]).sort_index()
    exposure = pd.read_csv(root/"reports/isomer_exposure.csv").set_index(["model","case"]).sort_index()
    ch = pd.read_csv(root/"reports/channel_budget.csv").query("run=='study'").set_index("model")
    scores = pd.read_csv(root/"study/scores.csv").set_index(["model","metric"])
    obs = scores.loc["lim2", "PRODUCT_ppb"].obs_mean
    grid = pd.read_csv(f/"chamber_grid.csv").set_index(["inferred_fraction","hono_scale","model"]).sort_index()
    previous = previous_grid(f, grid)
    if len(files) != 1127 or len(runs) != 2310 or len(grid) != 300:
        raise ValueError("Check the matched design before regenerating this edition")
    m3_tables(root, base, lookup, add)
    for m in [*REFERENCES, *TARGETS]:
        np.testing.assert_allclose(base.loc[m,"err_OH"],100*scores.loc[selectors.get(m,m),"OH_cm3"].nmae)
    for target in TARGETS:
        for ref in REFERENCES:
            data = both.loc[target,ref][OUTPUTS]
            np.testing.assert_allclose(data.drop("total").sum(), data.loc["total"], atol=1.e-7, rtol=2.e-8)
            np.testing.assert_allclose(data.loc["total","err_OH"], base.loc[target,"err_OH"]-base.loc[ref,"err_OH"])
    order = ["mcm", "novelli_mcm", "m1", "caltech", "m2", "m3", "lim1", "tier2_branching"]
    core = ["m1", "m2", "m3", "lim1", "lim2_rcc", "lim2"]
    physics = []
    for m in core:
        for site in ("I","II"):
            z = exposure.loc[m,site]
            physics.append(row(NAMES[m] if site=="I" else "", site, f"{z.beta_ppb_s:.2f}",
                               f"{z.K_beta_weighted*1.e3:.2f}", f"{z.Z_over_Zeq*100:.1f}",
                               f"{z.Z_ppb_s:.3f}", f"{z.k16_Z_weighted_s:.3f}", f"{z.F16_grid_ppb:.3f}"))
    add("Exposure", physics)
    for target, label in [(ucc, "Ucc"), (rcc, "Rcc")]:
        values = both.loc[target]
        parts = ["shift","equilibrium","exchange","partition","epoxide","background","total"]
        for key, name in (("err_OH","Oh"), ("err_products","Gc")):
            matrix = values[key].unstack()
            add(label+name, (row(NAMES[m], *(signed(matrix.loc[m,g], 3 if g=="epoxide" else 2)
                                             if pd.notna(matrix.loc[m,g]) else "---" for g in parts))
                               for m in order))
    case_rows = []
    for ref in ["lim1","m1","m2","m3"]:
        for target in TARGETS:
            vals = split.loc[target,ref].err_OH
            case_rows.append(row(NAMES[ref], target[-3:].upper(),
                                 *(signed(vals[g,c], 3) for g in ["shift","equilibrium","partition"] for c in ["I","II"])))
    add("ByCase", case_rows)
    add("FluxChange", (row(NAMES[ref] if g=="shift" else "", title,
                           *(signed(both.loc[ucc,ref,g][k], 3) for k in
                             ["F16_I","F16_II","F_HPALD","F_DHP","err_HO2","err_CO"]))
                       for ref in ["lim1","m3"] for g, title in
                       [("shift",r"\kshift"), ("equilibrium","$K$"), ("exchange","Other exchange"),
                        ("partition",r"$\alpha/\gamma$"), ("epoxide",r"\gfive"), ("total","Total")]
                       if (ucc,ref,g) in both.index))
    pairs = [(rcc, "RCC", "RCC"), (controls.loc[rcc, "control", "other_shift"].model, "UCC", "RCC"),
             (controls.loc[rcc, "control", "other_K"].model, "RCC", "UCC"), (ucc,"UCC","UCC")]
    add("Pair", (row(k, K, f"{base.loc[m,'mean_OH']/1.e6:.4f}",
                     *(f"{base.loc[m,key]:.3f}" for key in ["F16_II","err_OH","err_HO2","err_products","err_CO"]))
                 for m,k,K in pairs))
    changeset = ["err_OH", "err_HO2", "err_products", "err_CO"]
    diag = []
    for target in TARGETS:
        for test, title in zip(["off_I","off_II","off","slow"],["No I","No II","No I or II",r"Exchange $\div 5$"]):
            trial = controls.loc[target,"control",test]
            diag.append(row(target[-3:].upper(),title,*(signed(trial[k]) for k in ["F16_I","F16_II",*changeset])))
    add("Switch", diag)
    cross = []
    for m, label in [("m1", "M1"), ("m3","M2/M3"), ("lim1", "LIM1")]:
        for tag, name in [("err_OH","OH"), ("err_products","Products")]:
            x = interactions.loc[ucc,m][tag]
            cross.append(row(label, name, *(f"{x[k]:.2f}" for k in
                                            ["old_k_old_K","new_k_old_K","old_k_new_K","new_k_new_K"]),
                             signed(x["interaction"])))
    add("Cross", cross)
    panel = []
    for m, name in [("lim1","LIM1"),("m1","M1/M2"),("m3","M3")]:
        for j, site in enumerate(["I","II"]):
            trial = controls.loc[ucc,m,"old_hpald_"+site]
            panel.append(row(name, site, f"{REFERENCES[m].hpald[j]:.2f}", signed(trial.F_HPALD,3),
                             *(signed(trial[k],3) for k in changeset)))
    add("NetHpald", panel)
    add("Selectivity", (row(title, site, *(signed(controls.loc[ucc,"control",key+"_"+site][k],3)
                                           for k in ["F_HPALD","F_DHP",*changeset]))
                       for key, title in [("alpha90",r"$h_\alpha=0.90$"),("gamma10",r"$h_\gamma=0.10$")]
                       for site in ["I","II"]))
    add("Sources", (numbers(NAMES[m],ch.loc[m,["OH_photo","OH_DHP","OH_HPCE","OH_selected","OH_HO2_NO",
                                              "CO_selected"]]) for m in [*order,"lim2_rcc","lim2"]))
    add("Carbon", (numbers(NAMES[m],ch.loc[m,["GC_MVK_ppb","GC_MACR_ppb","GC_ISOPOOH_ppb","GC_PRODUCT_ppb"]],".4f")
                   for m in core))
    add("Nominal", (numbers(NAMES[selectors.get(m,m)], nominal.loc[m,["err_"+s for s in
                               ["OH","HO2","RO2","kOH","isoprene","products","CO"]]], ".2f")
                     for m in ["m0",*order,rcc,ucc]))
    add("LaterOh", (numbers(NAMES[selectors.get(m,m)],[data.loc[m,key] for data in [base,nominal]
                                                      for key in ["err_OH","err_OH_late"]], ".2f")
                    for m in ["m1","caltech","m2","m3","lim1",rcc,ucc]))
    cols = ["err_OH","err_HO2","err_RO2","err_kOH","err_isoprene","err_products","err_CO"]
    count = []
    for target in TARGETS:
        current = grid.xs(target,level="model")[cols]
        for m in ["m1","m2","m3","lim1"]:
            wins = (current < grid.xs(m,level="model")[cols]).sum()
            count.append(row(target[-3:].upper(),NAMES[m],*wins))
        wins = (current < previous.xs(target,level="model")[cols]).sum()
        count.append(row(target[-3:].upper(),"Earlier pair",*wins))
    add("Grid", count)
    # Keep the condensed closing tables tied to the same unrounded results.
    source = both.loc[ucc, "lim1"].err_OH
    add("SummaryChanges", (row(label, signed(source[key], 3 if key == "epoxide" else 2))
                           for key, label in [
                               ("shift", "New 1,6-H shift rates"),
                               ("equilibrium", "New equilibrium constants"),
                               ("exchange", r"Remaining \oxy\ exchange kinetics"),
                               ("partition", r"New $\alpha/\gamma$ branching"),
                               ("epoxide", "Epoxide chemistry"),
                               ("total", r"\textbf{Total change from LIM1 to LIM2-UCC}")]))
    oh = grid.err_OH.unstack("model")
    add("SummaryGrid", [row("Lower OH error", *(
        f"{(oh[ucc] < oh[m]).sum()}/{len(oh)}" for m in ["m1","caltech","lim1","m2","m3"]))])
    precision = []
    for dose, label in [("koh","Inferred"), ("logged","Nominal")]:
        for target in TARGETS:
            all_on = frozenset(groups("m3"))
            for key, title in [("epoxide_I","II"), ("epoxide_II","I"), (None,"Both")]:
                active = (all_on-{"epoxide"}) | ({key} if key else set())
                control = lookup[target, "m3", active]
                precision.append(row(label, target[-3:].upper(), title, *(
                    signed(runs.loc[(step,dose,target),field] - runs.loc[(step,dose,control),field],5)
                    for field in ("err_OH","err_CO") for step in (10,2))))
    add("Small", precision)
    from tools.reaction_budget import verify as verify_budget
    rx, changes_oh = verify_budget(root)
    rx, changes_oh = rx.loc["study"], changes_oh.loc["study","lim2"]
    add("OhBalance", (numbers(NAMES[m],rx.loc[m,["P","P_NO_HO2","P_HPALD","P_DHP","k_isoprene_s",
                                                    "k_loss_s","mean_OH"]]) for m in core))
    balance = []
    for m in ["m0","mcm","novelli_mcm","m1","caltech","m2","m3","lim1","tier2_branching","lim2_rcc"]:
        v = changes_oh.loc[m]
        direct = v.P_HPALD+v.P_DHP+v.P_HPCE
        rest = v.P_other+v.P_beta+v.P_water+v.P_HONO+v.derivative
        vals = [v.P_NO_HO2,direct,rest,v.loss_isoprene,v.loss_ISOPOOH+v.loss_other,v.total]
        np.testing.assert_allclose(sum(vals[:-1]),v.total,atol=2.e-10)
        balance.append(row(NAMES[m],*(signed(value,3) for value in vals)))
    add("OhComponents", balance)
    add("Macr", (numbers(NAMES[m],rx.loc[m,["MACR_initial","MACR_alkoxy","MACR_beta","MACR_other",
                                            "MACR_loss","MACR_dilution","MACR_GC"]]) for m in core))
    add("Alkoxy", (numbers(NAMES[m],rx.loc[m,["alkoxy_I_NO","MVK_alkoxy","MVK_beta","alkoxy_II_NO",
                                              "MACR_alkoxy","MACR_beta"]]) for m in core))
    if figures is not None:
        from tools import effect_figures as fig
        fig.ranking(figures,base)
        fig.first_shift(figures,e)
        fig.contributions(figures,both)
        fig.supply(figures,exposure)
        fig.budget(figures,ch,obs)
        fig.stress(figures,grid)


def assets(root=RESULTS, figures=None):
    """Read only summary files that accompany the reference edition."""
    study, reports = root / "study", root / "reports"
    data = ["% Generated by tools/paper_assets.py from the checked-in campaign tables.\n"]
    def add(name, rows):
        data.append(table(name, rows))
    scores = pd.read_csv(study / "scores.csv")
    ratios = metric_matrix(scores, "ratio")
    errors = 100 * metric_matrix(scores, "nmae")
    all_scores = pd.read_csv(reports / "all_scores.csv")
    run_ratios = metric_matrix(all_scores, "ratio", ["run", "model"])
    run_errors = 100 * metric_matrix(all_scores, "nmae", ["run", "model"])
    counts = metric_matrix(scores, "n")
    np.testing.assert_array_equal(counts, np.tile([314, 209, 158, 146, 12, 12, 385], (15, 1)))
    np.testing.assert_allclose(ratios, run_ratios.loc["study"])
    np.testing.assert_allclose(errors, run_errors.loc["study"])
    summary = pd.read_csv(study / "summary.csv").set_index("model")
    np.testing.assert_array_equal(summary.n_times, 385)
    rates = pd.read_csv(root / "reference_rates_all.csv").set_index(["model", "T_K", "site"])
    for model, aliases, pair in [("lim2-ucc", ("lim2", "lim2_ucc"), (9.37, .00972)),
                                 ("lim2-rcc", ("lim2_rcc",), (6.12, .00985))]:
        r = rates.loc[model]
        for alias in aliases:
            pd.testing.assert_frame_equal(r, rates.loc[alias])
        for site, (k, ratio), branch in [("C1", (1.198045, .005), .0002), ("C4", pair, .025)]:
            anchor = r.loc[298, site]
            np.testing.assert_allclose([anchor.k16_s, anchor.Keq_Z_beta, anchor.HPCE_from_gamma],
                                       [k, ratio, branch], rtol=1.e-10)
    r = rates.loc["lim2"]
    kinetic = []
    for temp in sorted(r.index.unique("T_K")):
        values = [rates.loc[model, temp, site] for model, site in
                  (("lim2", "C1"), ("lim2_rcc", "C4"), ("lim2", "C4"))]
        kinetic.append(row(temp, *(item for x in values for item in (f"{x.k16_s:.3f}", f"{x.Keq_Z_beta:.5f}"))))
    add("Kinetic", kinetic)
    add("Ratio", (numbers(NAMES[m], ratios.loc[m]) for m in MODELS))
    add("Error", (numbers(NAMES[m], errors.loc[m], ".2f") for m in MODELS))
    extra = ["m0_normalized", "caltech", "tier2_branching", "lim2_shift", "lim2_no_hpce", "lim2_fig3"]
    add("Extra", (numbers(NAMES[m], errors.loc[m], ".2f") for m in extra))
    paired = scores[scores.model == "lim2"].set_index("metric")
    match = []
    for key, name, scale, unit in zip(METRICS, LABELS, [1.e6, 1.e9, 1.e9, 1, 1, 1, 1],
                                      [r"$10^6$ \dens", r"$10^9$ \dens", r"$10^9$ \dens", r"\persec",
                                       "ppbv", "ppbv", "ppbv"]):
        x = paired.loc[key]
        match.append(row(name, unit, int(x.n), *(f"{v/scale:.3f}" for v in (x.obs_mean, x.model_mean, x.rmse)),
                         f"{x.ratio:.3f}", f"{x.correlation:.3f}"))
    add("Match", match)
    stages = ["novelli_mcm", "lim2_shift", "lim2_no_hpce", "lim2"]
    add("Stage", (numbers(NAMES[m], ratios.loc[m, ["OH_cm3", "HO2star_cm3", "PRODUCT_ppb", "CO_delta_ppb"]], ".4f")
                  for m in stages))
    windows = pd.read_csv(study / "injection_scores.csv").query('model == "lim2"')
    win = metric_matrix(windows, "ratio", "injection")
    np.testing.assert_array_equal(metric_matrix(windows, "n", "injection").sum(), counts.loc["lim2"])
    add("Window", (numbers(i, win.loc[i]) for i in [1, 2, 3]))
    add("Schedule", (numbers(label, run_ratios.loc[run, "lim2"]) for run, label in
                     [("study", "Inferred"), ("logged", "Nominal"), ("tier2", "Pulses")]))
    transfer = []
    for run, day, no in [("day18", "18 July", 291), ("day19", "19 July", 447), ("logged", "20 July", 126)]:
        keys = ["OH_cm3", "HO2star_cm3", "PRODUCT_ppb"]
        transfer.append(row(day, no, *(f"{run_errors.loc[(run,m),k]:.2f}" for k in keys for m in ["lim1", "lim2"])))
    add("Transfer", transfer)
    python = pd.read_csv(reports / "python_comparison.csv")
    py = metric_matrix(python.query('window == "all"'), "nmae")
    add("Python", (numbers(NAMES[m], py.loc[m], ".2f", 100) for m in ["reduced_python", "tier2_branching", "lim2"]))
    fates = pd.read_csv(reports / "peroxy_fates.csv").set_index(["species", "model"])
    seven = fates.loc[7]
    lossrows = []
    for m in MODELS:
        x = seven.loc[m]
        vals = [x.H16_ppb, x.H15_ppb, x.NO_ppb, x.HO2_ppb, x.NO3_ppb + x.RO2_ppb]
        np.testing.assert_allclose(sum(vals), x.total_ppb, rtol=1.e-9)
        np.testing.assert_allclose(x.shift_fraction, sum(vals[:2])/x.total_ppb)
        lossrows.append(row(NAMES[m], *(f"{100*v/x.total_ppb:.2f}" for v in vals),
                            f"{100*x.shift_fraction:.2f}", f"{100*fates.loc[(6, m),'shift_fraction']:.2f}"))
    add("Loss", lossrows)
    formed = pd.read_csv(study / "formation.csv").query('model == "lim2"').sort_values("injection")
    gross = formed.sum(numeric_only=True)
    grow = []
    for case, site in (("I", "C1"), ("II", "C4")):
        flux = gross[f"F16_{site}_ppb"]
        products = [gross[f"F_{key}_{site}_ppb"] for key in ["HPALD", "DHP", "HPCE"]]
        np.testing.assert_allclose(products, flux * r.loc[298, site][["HPALD_yield","diHPCARP_yield","HPCE_yield"]].to_numpy(),
                                   rtol=5.e-9, atol=1.e-10)
        grow.append(row(case, f"{flux:.4f}", f"{products[0]:.4f}", f"{products[1]:.4f}",
                        f"{products[2]*1000:.4f}", f"{100*products[2]/flux:.3f}"))
    add("Gross", grow)
    epox_i, epox_ii = 1000*gross[["F_HPCE_C1_ppb","F_HPCE_C4_ppb"]]
    add("SummaryEpoxide", [row(f"{epox_i:.3f} pptv", f"{epox_ii:.2f} pptv",
                               f"{100*epox_ii/(epox_i+epox_ii):.2f}" + r"\%")])
    add("Product", (row(NAMES[m], f"{x.mean_HPALD1_ppb:.4f}", f"{x.mean_HPALD4_ppb:.4f}",
                        f"{x.mean_HPCE1_ppt:.4f}", f"{x.mean_HPCE4_ppt:.3f}") for m, x in
                    summary.loc[["lim1", "lim2_shift", "lim2_no_hpce", "lim2", "lim2_rcc", "lim2_fig3"]].iterrows()))
    bulk = []
    for m, paper in zip(["novelli_mcm", "m1", "m2", "m3", "lim1", "lim2_rcc", "lim2"],
                        ["0.002", "0.002", "0.006", "0.006", "0.008", "---", "---"]):
        x = summary.loc[m]
        bulk.append(row(NAMES[m], paper, *(f"{v:.5f}" for v in
                        [x.pool_weighted_kbulk_s, x.mean_kbulk_ss_s, x.mean_kbulk_ss_298_s])))
    add("Bulk", bulk)
    regen = pd.read_csv(reports / "oh_regeneration.csv").query('model=="lim2"').set_index("run")
    force = pd.read_csv(reports / "forcing_sensitivity.csv").query('model=="lim2" and metric=="OH_cm3"')
    regenrows = []
    for x in force.query('scan=="hono_scale"').sort_values("value").itertuples():
        p = regen.loc[x.run]
        np.testing.assert_allclose(p.proxy_pooled, 1 - p.primary_cm3_s/p.obs_loss_cm3_s)
        regenrows.append(row(f"{x.value:.1f}", f"{x.ratio:.3f}", f"{100*x.nmae:.2f}", f"{p.primary_cm3_s/1.e6:.3f}",
                             f"{p.model_loss_cm3_s/1.e6:.2f}", f"{p.proxy_median:.3f}", f"{p.model_median:.3f}"))
    add("Source", regenrows)

    controls = []
    nominal_errors = 100 * metric_matrix(pd.read_csv(root / "nominal_controls" / "scores.csv"), "nmae")
    np.testing.assert_allclose(nominal_errors.loc["lim2"], run_errors.loc["logged", "lim2"])
    ctrl = pd.read_csv(root / "assumptions" / "summary.csv").set_index("model")
    for m in ["lim2", "constant_c1", "constant_c4", "native_ratio"]:
        pct = 100 * (ctrl.loc[m].mean_OH_cm3 / ctrl.loc["lim2"].mean_OH_cm3 - 1)
        vals = [series.loc[m, key] for series in (run_errors.loc["assumptions"], nominal_errors)
                for key in ("OH_cm3", "ISOP_ppb", "PRODUCT_ppb")]
        controls.append(row(NAMES[m], signed(pct), *(f"{v:.2f}" for v in vals)))
    add("Control", controls)
    gamma = pd.read_csv(study / "lim2" / "sensitivity.csv")
    gamma = gamma[gamma.kind.str.startswith("gamma5_")]
    gamma_rows = []
    for site, roman, species in [("C1", "I", "HPCE1_ppt"), ("C4", "II", "HPCE4_ppt")]:
        one = gamma[gamma.parameter == "HPCE_from_gamma_" + site]
        for value, trial in one.groupby("high_input"):
            p = trial.set_index("metric")
            gamma_rows.append(row(roman, f"{100*value:.2f}", f"{p.loc[species,'high_mean']:.4f}",
                                  *(signed(p.loc[key, "response_pct"], 5)
                                    for key in ["OH_cm3", "PRODUCT_ppb", "CO_delta_ppb"])))
    add("Gamma", gamma_rows)
    shifts = []
    dose = []
    local, effect, fits = [], [], []
    for folder, run, title in [(study, "study", "Inferred"), (root / "nominal_sensitivity", "logged", "Nominal")]:
        trials = pd.read_csv(folder / "sensitivity_scores.csv")
        if len(trials) != 115 * 7:
            raise ValueError(f"{folder} has an incomplete sensitivity analysis")
        for model in ["lim1", "lim2", "lim2_rcc"]:
            sl = trials.query("model == @model")
            np.testing.assert_allclose(sl.base_nmae, sl.metric.map(run_errors.loc[run, model]) / 100)
            np.testing.assert_allclose(sl.delta_nmae_pp, 100*(sl.nmae-sl.base_nmae), atol=1.e-10)
            delta = metric_matrix(sl.query('kind=="factor"'), "delta_nmae_pp", "parameter")
            s = pd.read_csv(folder / model / "sensitivity.csv")
            factor = s.query('kind=="factor"').pivot(index="parameter", columns="metric", values="response_pct")
            if model == "lim2":
                shifts.append(delta)
                for name, label in zip(["k16_C1", "k16_C4"], ["I", "II"]):
                    dose.append(row(title, label, *(signed(v) for v in [factor.loc[name, "OH_cm3"],
                                    factor.loc[name, "PRODUCT_ppb"], *delta.loc[name, ["OH_cm3", "ISOP_ppb", "PRODUCT_ppb"]]])))
            if run != "study":
                continue
            if model == "lim2":
                add("SummaryShift", (row(label, *(
                    signed(factor.loc["k16_"+site, key], places)
                    for site, key in zip(("C1","C4"), fields)))
                    for label, places, fields in [
                        ("Mean OH", 2, ["OH_cm3","OH_cm3"]),
                        ("Mean $Z$-peroxy concentration", 1, ["Z1_cm3","Z4_cm3"]),
                        ("Mean 1,6-H reaction flux", 1, ["F16_C1","F16_C4"])]))
            centered = s.query('kind in ("rate_1pct","branch_1pp") and metric=="OH_cm3"').set_index("parameter")
            for site, roman in (("C1", "I"), ("C4", "II")):
                k = "k16_" + site
                label = NAMES[model] + " " + roman
                local.append(row(label, signed(centered.loc[k].response_pct, 4),
                                 signed(centered.loc["alpha_"+site].response_pct, 4),
                                 *(signed(factor.loc[base+site,"OH_cm3"]) for base in ["k16_", "Keq_", "JHPALD_", "HPALD_OH_"])))
                fits.append(changes(label, delta.loc[k]))
            if model == "lim2_rcc":
                continue
            for key, label in [("JHPALD","HPALD photolysis"), ("diHPCARP_shift", "di-HPCARP shift"),
                               ("MVK_MACR_HC4_OH", r"MVK, MACR, C$_4$ + OH"), ("ISOPOOH_OH","ISOPOOH + OH"),
                               ("IEPOX_OH","IEPOX + OH"), ("later_carbonyl_OH","Later carbonyls + OH"),
                               ("later_photolysis","Later photolysis"), ("HCHO_OH","HCHO + OH")]:
                if model == "lim1":
                    effect.append([label, signed(factor.loc[key, "OH_cm3"], 3)])
                else:
                    line = next(line for line in effect if line[0] == label)
                    line.extend([signed(factor.loc[key,"OH_cm3"], 3), signed(factor.loc[key,"CO_delta_ppb"]),
                                 signed(delta.loc[key,"OH_cm3"]), signed(delta.loc[key,"PRODUCT_ppb"])])
    add("Local", local)
    add("Fit", fits)
    add("Dose", dose)
    add("Later", (row(*line) for line in effect))
    if figures is not None:
        from tools import paper_figures
        figures.mkdir(exist_ok=True, parents=True)
        paper_figures.overview(figures, seven, ratios)
        paper_figures.tradeoffs(figures, shifts)
        paper_figures.transfer(figures, run_ratios)
        paper_figures.products(figures, formed)
    case_i_tables(root, figures, add)
    effect_assets(root, figures, add)
    return "\n".join(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Compare the TeX rows with the reference summaries")
    check = parser.parse_args().check
    path = PAPER / "tables.tex"
    contents = assets(figures=None if check else PAPER / "figures")
    if check:
        if path.read_text() != contents:
            raise SystemExit("Stale LaTeX tables. Review the results, then run make paper-assets.")
        print("All LaTeX table rows match the reference summaries.")
    else:
        path.write_text(contents)
        print("Wrote", path, "and the comparison figures.")
