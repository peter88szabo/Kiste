"""Write the same experiment notes and quantitative tables to Markdown and offline HTML."""
from base64 import b64encode
from html import escape

import numpy as np
import pandas as pd

from kiste_io import COMPARISONS

SIGNALS = dict(zip(COMPARISONS, ["OH", "HO₂*", "RO₂*", "kOH", "Isoprene", "Product", "ΔCO"]))
UNITS = ["10⁶ cm⁻³", "10⁹ cm⁻³", "10⁹ cm⁻³", "s⁻¹", "ppbv", "ppbv", "ppbv"]
SCALES = [1.e-6, 1.e-9, 1.e-9, 1, 1, 1, 1]
DISPLAY = {
    "mcm": "York MCM", "novelli_mcm": "Novelli MCM", "m0_normalized": "M0 normalized",
    "tier2_branching": "Tier-2 branching", "caltech": "Tier-2 Caltech",
    "lim2_shift": "LIM2 first generation", "lim2_no_hpce": "LIM2 without HPCE",
    "lim2": "LIM2-UCC", "lim2-ucc": "LIM2-UCC", "lim2-rcc": "LIM2-RCC",
    "lim2_rcc": "LIM2-RCC", "lim2_ucc": "LIM2-UCC", "lim2_fig3": "LIM2 Fig. 3", "constant_c1": "Constant k₁,₆ I",
    "constant_c4": "Constant k₁,₆ II", "native_ratio": "LIM2 York Z/β",
    **{k: k.upper() for k in ("lim1", "m0", "m1", "m2", "m3")},
}
CSS = """
:root {color-scheme:light; --ink:#142f40; --line:#d6e1e4; --teal:#026961}
* {box-sizing:border-box}
body {margin:0;color:var(--ink);background:#f4f7f7;font:16px/1.53 system-ui,sans-serif}
article {max-width:1110px;margin:0 auto;padding:36px 5% 55px;background:white;border-top:7px solid var(--teal)}
header {font-weight:650;font-size:12px;letter-spacing:2px;color:var(--teal)}
h1,h2,h3 {line-height:1.2;break-after:avoid}
h1 {font-size:clamp(26px,4vw,36px);margin:14px 0}
h2 {border-top:1px solid var(--line);margin:36px 0 15px;padding-top:21px;font-size:24px}
h3 {font-size:19px;color:var(--teal);margin-top:24px}
p {margin:12px 0;max-width:86ch}
a {color:#18598b;text-underline-offset:3px}
nav {display:flex;flex-wrap:wrap;gap:6px 20px;margin:18px 0 22px;font-size:14px}
section {overflow-x:auto;margin:16px 0}
table {border-collapse:collapse;width:100%;font-size:14px;font-variant-numeric:tabular-nums}
th,td {padding:8px 9px;border-bottom:1px solid var(--line);text-align:right;white-space:nowrap}
th {background:#153f52;color:white;text-align:right;font-size:13px;font-weight:600}
tr:nth-child(even) {background:#f5f8f8}
tr.mark {background:#e4f3ef;font-weight:600}
td:first-child,th:first-child {text-align:left}
figure {margin:25px auto;break-inside:avoid}
figcaption {font-size:14px;color:#425962;margin:4px 0 10px}
img {display:block;margin:auto;max-width:100%;max-height:92vh;height:auto;width:auto}
ul {padding-left:22px}
@media print {body {background:white;font-size:10pt} article {padding:0} nav {display:none}
section {overflow:visible} td,th {padding:4px 5px;font-size:8pt} img {max-height:205mm}
a {color:var(--ink);text-decoration:none} tr {break-inside:avoid} }
"""


def display(name):
    return DISPLAY.get(name, name)


def clock(seconds):
    hour, rest = divmod(int(seconds), 3600)
    return f"{hour:02}:{rest//60:02}:{rest%60:02}"


def number(value, fmt=".3f"):
    return format(value, fmt).replace("-", "−") if np.isfinite(value) else "—"


class Report:
    """Plain-text content with optional figures. HTML embeds images for offline reading."""

    def __init__(self, path, title):
        self.path, self.title = path, title
        self.md = ["# " + title, ""]
        self.html = []
        self.nav = []

    def section(self, text, level=2):
        self.md += ["#" * level + " " + text, ""]
        anchor = "section-" + str(len(self.nav))
        self.nav.append(f'<a href="#{anchor}">{escape(text)}</a>')
        self.html.append(f'<h{level} id="{anchor}">{escape(text)}</h{level}>')

    def paragraph(self, text):
        self.md += [text, ""]
        self.html.append("<p>" + escape(text) + "</p>")

    def table(self, headers, rows):
        rows = [list(map(str, row)) for row in rows]
        if not rows:
            return
        self.md.extend(["| " + " | ".join(headers) + " |", "|:--|" + "--:|"*(len(headers)-1)])
        self.html.append("<section><table><thead><tr>" +
                         "".join("<th>" + escape(v) + "</th>" for v in headers) + "</tr></thead><tbody>")
        for row in rows:
            self.md.append("| " + " | ".join(row) + " |")
            tag = '<tr class="mark">' if row[0] == "LIM2-UCC" else "<tr>"
            self.html.append(tag + "".join("<td>" + escape(v) + "</td>" for v in row) + "</tr>")
        self.html.append("</tbody></table></section>")
        self.md.append("")

    def figure(self, stem, caption):
        name = f"plots/{stem}.png"
        path = self.path / name
        if not path.is_file():
            return
        self.md += [f"![{caption}]({name})", "", f"[{caption}](plots/{stem}.pdf)", ""]
        img = b64encode(path.read_bytes()).decode("ascii")
        self.html.append(f'<figure><img alt="{escape(caption)}" loading="lazy" src="data:image/png;base64,{img}">'
                         f'<figcaption>{escape(caption)}</figcaption></figure>')

    def links(self, entries):
        self.html.append("<ul>")
        for label, url in entries:
            self.md.append(f"* [{label}]({url})")
            self.html.append(f'<li><a href="{escape(url)}">{escape(label)}</a></li>')
        self.html.append("</ul>")
        self.md.append("")

    def write(self):
        (self.path/"report.md").write_text("\n".join(self.md) + "\n", encoding="utf-8")
        page = ['<!doctype html><html lang="en"><meta charset="utf-8">',
                '<meta name="viewport" content="width=device-width,initial-scale=1">',
                "<title>" + escape(self.title) + "</title><style>" + CSS + "</style>",
                "<body><article><header>KISTE &nbsp; / &nbsp; ISOPRENE OXIDATION</header>",
                "<h1>" + escape(self.title) + "</h1><nav>" + "".join(self.nav) + "</nav>",
                *self.html, "</article></body></html>"]
        (self.path/"report.html").write_text("\n".join(page), encoding="utf-8")


def score_table(doc, scores, field, fmt=".3f", scale=1):
    pivot = scores.pivot(index="model", columns="metric", values=field).reindex(
        index=scores.model.unique(), columns=list(SIGNALS))
    doc.table(["Model", *SIGNALS.values()],
              [[display(name), *[number(x*scale, fmt) for x in row]] for name, row in pivot.iterrows()])


def measurement_summary(doc, scores, focus):
    selected = scores[scores.model == focus].set_index("metric")
    label = display(focus)
    if "OH_cm3" in selected.index:
        oh = selected.loc["OH_cm3"]
        doc.paragraph(f"At the {int(oh.n)} OH observations, {label} gives a mean of {oh.model_mean/1e6:.2f} "
                      f"× 10⁶ molecules cm⁻³. The measured mean is {oh.obs_mean/1e6:.2f} × 10⁶ molecules cm⁻³. "
                      f"The mean bias is {number(100*oh.normalized_mean_bias,'+.1f')}% and "
                      f"the time-series correlation is {number(oh.correlation,'.2f')}.")
    if {"lim1", "lim2"} <= set(scores.model):
        errors = scores.pivot(index="metric", columns="model", values="nmae")
        delta = 100*(errors.lim2-errors.lim1).dropna()
        if not delta.empty:
            doc.paragraph(f"LIM2-UCC has a smaller normalized mean absolute error than LIM1 for "
                          f"{int((delta<0).sum())} of {len(delta)} signals. The largest absolute change is "
                          f"for {SIGNALS[delta.abs().idxmax()]} at "
                          f"{number(delta.loc[delta.abs().idxmax()],'+.2f')} percentage points. "
                          "A negative change means closer agreement with the samples.")
    if {"lim2", "lim2_rcc", "m3"} <= set(scores.model):
        errors = 100*scores.pivot(index="metric", columns="model", values="nmae")
        doc.section("Case II and the comparison with M3")
        doc.paragraph("LIM2-UCC pairs 9.37 s⁻¹ with Z/β = 0.00972 at 298 K. LIM2-RCC pairs "
                      "6.12 s⁻¹ with 0.00985. Both use the temperature profiles and the same product yields.")
        for metric in ("OH_cm3", "PRODUCT_ppb", "CO_delta_ppb"):
            if metric in errors.index:
                row = errors.loc[metric]
                doc.paragraph(f"{SIGNALS[metric]} NMAE is {row.lim2:.2f}% for UCC, "
                              f"{row.lim2_rcc:.2f}% for RCC and {row.m3:.2f}% for M3.")
        doc.figure("lim2_comparison", "Both Case II calculations with LIM1, M3 and SAPHIR.")
    doc.section("Measured and predicted signals")
    doc.paragraph("HO₂* and RO₂* include the LIF interference correction. Product denotes the GC signal "
                  "for MVK, MACR and the five ISOPOOH isomers combined. ΔCO is the change in CO. "
                  "Each signal uses its own valid observations. Gaps are left unfilled.")
    doc.figure("leuven" if (doc.path / "plots/leuven.png").is_file() else "kinetics",
               "Predictions and chamber observations. Vertical lines mark injection starts.")
    rows = []
    for (metric, name), scale, unit in zip(SIGNALS.items(), SCALES, UNITS):
        if metric not in selected.index:
            continue
        row = selected.loc[metric]
        rows.append([name, unit, int(row.n), number(row.obs_mean*scale), number(row.model_mean*scale),
                     number(row.rmse*scale), number(row.correlation), number(row.nmae*100, ".1f")])
    doc.section(f"{label} at the sampling times", 3)
    doc.table(["Signal", "Units", "n", "Measured", label, "RMSE", "r", "NMAE (%)"], rows)
    doc.paragraph("RMSE is the root mean square error in the signal units. The correlation r measures "
                  "co-variation over time. NMAE divides mean absolute error by the mean absolute observation.")
    doc.section("Mean model divided by mean observation", 3)
    score_table(doc, scores, "ratio")
    doc.paragraph("Unity means the means agree. A ratio near one can mask differences in the timing or amplitude "
                  "of individual peaks. The direction of this ratio is model divided by measurement.")
    doc.figure("bias", "Mean bias relative to the measurements in percent.")
    doc.section("Normalized mean absolute error (%)", 3)
    score_table(doc, scores, "nmae", ".1f", 100.)
    doc.paragraph("Smaller values indicate closer agreement. These statistics share observations across models "
                  "and do not constitute independent tests of each rate coefficient.")
    if (doc.path/"plots/leuven.png").is_file():
        doc.figure("kinetics", "Chamber signals for the reference mechanisms.")
    doc.figure("branching", "Comparison of the selected kinetic and branching schemes.")


def dosing(doc, setup, folder):
    if setup.events.empty:
        return
    measured = not setup.observations.empty
    doc.section("Injections and forcing")
    rows = []
    for row in setup.events.itertuples():
        rows.append([row.species, clock(row.start_s) if measured else f"{row.start_s:g}", f"{row.duration_s:g}",
                     number(row.nominal_ppb), number(row.amount_ppb)])
    doc.table(["Species", "Start UTC" if measured else "Start (s)", "Duration (s)",
               "Nominal (ppbv)", "Applied (ppbv)"], rows)
    doc.paragraph("The dose is the total addition over the stated interval. Zero duration means a pulse. "
                  "Later injections enter a chamber that retains reactants and products from earlier additions.")
    if not measured:
        return
    if not np.allclose(setup.events.amount_ppb, setup.events.nominal_ppb):
        doc.paragraph("The applied isoprene amounts here use the Tier-2 OH-reactivity jump estimator. "
                      "This reuses kOH information, so kOH agreement is partly constrained by the input.")
    env = setup.settings
    held = [tag for tag in ("NO", "NO2", "O3", "HONO") if env["hold_"+tag.lower()]]
    doc.paragraph(f"Constrained species include {', '.join(held) or 'none'}. "
                  f"The HONO input is {env['hono_cm3']:.4g} molecules cm⁻³. The HCHO wall source is "
                  f"{env['hcho_ppb_h']:g} ppbv h⁻¹ at J(NO₂) = 0.005 s⁻¹. The OH background sink is "
                  f"{env['background_s']:g} s⁻¹. The maximum forcing interval is {env['forcing_step_s']:g} s.")
    if np.isclose(env["hono_cm3"], 3139441162.330578):
        doc.paragraph("The common effective HONO comes from an early OH fit in the reduced 20 July model. "
                      "The HCHO wall source is approximate. No mechanism received a separate fit. "
                      "The instrumental EDF contains no independent HONO calibration.")
    if setup.day == "18 July 2016":
        doc.paragraph("The log records roof closure starting at 15:16. Photolysis stops at 15:17:30 UTC, "
                      "when the EDF closure flag reaches 0.5. The final three samples remain in the comparison.")
    if setup.day == "19 July 2016" and env["hold_no"]:
        doc.paragraph("The measured NO series includes the 10:20 NO addition. Constraining NO avoids adding "
                      "the same pulse twice. The first isoprene feed begins before the first EDF row.")
    doc.figure("full_day", "The shaded period uses the measured environment. Conditions outside this interval are extrapolated.")
    if (folder/"injection_scores.csv").exists():
        doc.figure("injections", "Model bias in the intervals starting at successive isoprene injections.")


def chemistry_summary(doc, summary, formation, focus):
    doc.section("Case I and Case II products")
    doc.paragraph("Case I denotes OH addition to C1 and Case II addition to C4. The table gives means at all "
                  "analysis times. HPALD is in ppbv and HPCE in pptv. The bulk rate divides the sum of "
                  "the 1,6-H fluxes by the sum of the primary peroxy pools. It differs from the rate per Z isomer.")
    doc.table(["Model", "Bulk (s⁻¹)", "HPALD I", "HPALD II", "HPCE I", "HPCE II"],
              [[display(t.model), number(t.pool_weighted_kbulk_s, ".5f"), number(t.mean_HPALD1_ppb, ".4f"),
                number(t.mean_HPALD4_ppb, ".4f"), number(t.mean_HPCE1_ppt, ".4g"), number(t.mean_HPCE4_ppt, ".4g")]
               for t in summary.itertuples()])
    if not formation.empty:
        f = formation[formation.model == focus].sum(numeric_only=True)
        a = f.F_HPCE_C1_ppb + f.F_HPCE_C4_ppb
        total = sum(v for k, v in f.items() if k.startswith("F_"))
        if a > 0 and total > 0:
            doc.paragraph(f"For {display(focus)}, gross production from the first feed through the last analysis time "
                          f"includes {1000*a:.2f} pptv equivalent of HPCE. This is {100*a/total:.3f}% of the "
                          f"tracked shift products. Case II contributes {100*f.F_HPCE_C4_ppb/a:.2f}% of the HPCE. "
                          "Gross formation integrates the reaction flux before product loss and dilution.")
    doc.paragraph("HPCE is a model prediction. The standard LIM2 file uses dilution as its only loss "
                  "and holds the V3 γ5 fractions at their 300 K, 760 Torr values. "
                  "The measured signals contain no specific HPCE observation.")
    doc.figure("products", "Primary Z peroxy radicals, di-HPCARP, HPALD and HPCE. The vertical scales differ by case.")
    doc.figure("rates", "Intrinsic 1,6-H rates, bulk conversion and reaction fluxes.")


def sensitivity_section(doc, model, source, fitted):
    data = pd.read_csv(source / model / "sensitivity.csv")
    label = display(model)
    doc.section(f"Sensitivity analysis for {label}")
    cols = ["kind","parameter","low_input","high_input"]
    nchanges = len(data.drop_duplicates(cols))
    doc.paragraph(f"The {nchanges} comparisons use one change at a time. Responses are percent changes in the "
                  "model means over all analysis times. The centered tests report half the difference between "
                  "the upper and lower runs divided by the baseline, expressed in percent. "
                  "A dash marks an undefined response, including zero baseline concentration.")
    if model == "lim1":
        doc.paragraph("For LIM1, α specifies the direct HPALD fraction. The remaining fraction forms di-HPCARP.")
    if model in ("lim2", "lim2-ucc", "lim2-rcc", "lim2_ucc", "lim2_rcc"):
        doc.paragraph("For LIM2, α specifies the site of oxygen capture. The complementary fraction γ decreases "
                      "when α increases. The γ5 yield is conditional on γ capture. The two cases are perturbed separately.")
    chosen = [("rate_1pct", "k16", "1,6-H +1%"), ("branch_1pp", "alpha", "α +1 point"),
              ("factor", "k16", "1,6-H ×2"), ("factor", "Keq", "Z/β ×2"),
              ("factor", "JHPALD", "HPALD light ×2"), ("yield", "HPALD_from_alpha", "HPALD from α ×0.9"),
              ("gamma5_off", "HPCE_from_gamma", "γ5 off"), ("gamma5_high", "HPCE_from_gamma", "γ5 upper value")]
    rows = []
    for kind, field, title in chosen:
        for tag, case in [("C1","I"),("C4","II")]:
            subset = data[(data.kind == kind) & (data.parameter == field+"_"+tag)]
            if not subset.empty:
                vals = subset.set_index("metric").response_pct
                rows.append([case + "   " + title, *[number(vals[k], "+.4g") for k in SIGNALS]])
    doc.table(["Perturbation", *SIGNALS.values()], rows)
    doc.figure(model+"_hshift", "Change in product means for a 1% increase in the 1,6-H rate.")
    doc.figure(model+"_branching", "Change in product means for a one percentage point increase in α.")
    doc.figure(model+"_product_sensitivity", "Product response to rate doubling and larger branching changes.")
    doc.figure(model+"_yields", "Effect of branching and HPALD selectivity on measured signals and predicted products.")
    doc.figure(model+"_gamma5", "γ5 sensitivity within each γ branch. The figure reading is a separate sensitivity case.")
    doc.figure(model+"_wall", "HCHO wall source alternatives at fixed chemistry.")
    if not fitted.empty and model in set(fitted.model):
        trials = fitted[(fitted.model == model) & (fitted.side == "trial")]
        doc.section(f"{label} fit under perturbations", 3)
        doc.paragraph("These comparisons use the measurement times for each instrument. A negative change "
                      "in normalized mean absolute error (NMAE) means closer agreement. Values are differences "
                      "in percentage points. The perturbations are diagnostics, without re-fitting HONO or doses.")
        for site, case in [("C1","I"),("C4","II")]:
            sub = trials[(trials.kind == "factor") & (trials.parameter == "k16_"+site)].set_index("metric")
            if {"OH_cm3", "PRODUCT_ppb"} <= set(sub.index):
                doc.paragraph(f"Doubling the Case {case} shift changes OH NMAE by "
                              f"{number(sub.at['OH_cm3','delta_nmae_pp'],'+.2f')} points and product NMAE by "
                              f"{number(sub.at['PRODUCT_ppb','delta_nmae_pp'],'+.2f')} points.")
        doc.figure(model+"_hshift_traces", "Baseline and doubled-shift trials sampled on the original EDF time grid.")
        doc.figure(model+"_fit", "Change in NMAE for each one-sided trial and measured signal.")
    files = [("Full sensitivity table", f"{model}/sensitivity.csv")]
    if (source/model/"sensitivity_timeseries.csv").is_file():
        files.append(("Perturbed time series", f"{model}/sensitivity_timeseries.csv"))
    doc.links(files)


def write_report(folder, series, setup, scores, summary, studies, study_source=None):
    """Report only data generated by this run, even inside a reused output directory."""
    measured = not setup.observations.empty
    title = f"SAPHIR chamber study · {setup.day}" if measured else "Isoprene box experiment"
    doc = Report(folder, title)
    focus = "lim2" if "lim2" in series else next(iter(series))
    n = len(series)
    doc.paragraph(f"Kiste simulated {n} {'mechanism' if n == 1 else 'mechanisms'} in one well-mixed box. "
                  "LIM denotes the Leuven Isoprene Mechanism. The model identifiers match the saved input filenames.")
    if measured:
        obs = setup.observations
        doc.paragraph(f"The {len(obs)} SAPHIR samples span {clock(obs.time_s.iloc[0])} to "
                      f"{clock(obs.time_s.iloc[-1])} UTC at {obs['T'].min():.2f}–{obs['T'].max():.2f} K. "
                      f"Measured NO averages {obs.M_NO.mean()*1000:.1f} pptv. "
                      "All mechanisms use the same event schedule and forcing.")
    if not scores.empty:
        measurement_summary(doc, scores, focus)
    else:
        doc.paragraph("The run has no paired measurement scores. Model outputs are predictions.")
        doc.figure("kinetics", "Radical, reactivity and gas-phase time series.")
    dosing(doc, setup, folder)

    def table(name):
        return pd.read_csv(folder/name) if (folder/name).is_file() else pd.DataFrame()

    chemistry_summary(doc, summary, table("formation.csv"), focus)
    fitted = table("sensitivity_scores.csv")
    for model in studies:
        sensitivity_section(doc, model, study_source or folder, fitted)
    doc.section("Files and provenance")
    doc.paragraph("Each model folder contains the model and experiment namelists, forcing, injection events, "
                  "solver log, reference rates and time series. The manifest identifies the solver, inputs and outputs. "
                  "Use the archived files to reproduce the calculation when the working presets have changed.")
    common = [("figures.pdf", "All figures as a vector PDF"), ("scores.csv","Measurement-window scores"),
              ("injection_scores.csv","Scores after each injection"), ("formation.csv","Gross formation by interval"),
              ("summary.csv","Window means and peak concentrations"), ("sensitivity_scores.csv","Perturbed scores"),
              ("injections.csv","Applied injections"), ("settings.yaml","Experiment settings"),
              ("manifest.json","Reproducibility manifest")]
    doc.links([(title, f) for f, title in common if f == "manifest.json" or
               (folder/f).is_file() or (f in ("injections.csv","settings.yaml") and study_source)])
    doc.links([(display(m) + " time series", f"{m}/timeseries.csv") for m in series])
    doc.links([(f.stem.replace("_", " "), "plots/"+f.name) for f in sorted((folder/"plots").glob("*.pdf"))])
    doc.links([("Master Chemical Mechanism v3.3.1", "https://mcm.york.ac.uk/MCM/"),
               ("Novelli et al. (2020) chamber study and supplement", "https://acp.copernicus.org/articles/20/3333/2020/"),
               ("Peeters et al. (2014) LIM1 rate laws", "https://doi.org/10.1021/jp5033146")])
    doc.write()
