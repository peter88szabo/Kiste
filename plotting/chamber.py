"""Publication figures from the Fortran diagnostics and unfilled SAPHIR samples."""
import math
from functools import partial
from string import ascii_lowercase

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap, SymLogNorm, Normalize
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

from kiste_io import COMPARISONS

INK = "#162e40"
MUTED = "#536974"
WARM = "#c74320"
PALETTE = {
    "mcm": ("York MCM", "#53506f", "-"),
    "novelli_mcm": ("Novelli MCM", "#225f9a", "-"),
    "m0": ("M0", "#868c98", "--"),
    "m0_normalized": ("M0 normalized", "#414955", ":"),
    "m1": ("M1 · Caltech", "#ba8521", "-."),
    "m2": ("M2", "#008679", "-"),
    "m3": ("M3", "#7d43a1", "-"),
    "m3_case2_ucc": ("M3 + Case II UCC", "#007569", "--"),
    "m3_case2_rcc": ("M3 + Case II RCC", "#2565a2", "-."),
    "lim1": ("LIM1", "#3365aa", "--"),
    "tier2_branching": ("Tier-2 branching", "#a67009", "--"),
    "caltech": ("Tier-2 Caltech", "#c78224", "-."),
    "lim2_shift": ("LIM2 · first generation", "#396486", "-."),
    "lim2_no_hpce": ("LIM2 · no HPCE", "#308077", "--"),
    "lim2_fig3": ("Fig. 3 estimate", "#889228", ":"),
    "lim2": ("LIM2-UCC", WARM, "-"),
    "lim2-ucc": ("LIM2-UCC", WARM, "-"),
    "lim2-ucc_previous": ("UCC with earlier Case I", "#155687", "--"),
    "lim2-rcc_previous": ("RCC with earlier Case I", WARM, "-."),
    "lim2-rcc": ("LIM2-RCC", "#267986", "--"),
    "lim2_rcc": ("LIM2-RCC", "#267986", "--"),
    "lim2_ucc": ("LIM2-UCC", "#267986", "--"),
    "constant_c1": ("Constant k₁,₆ I", "#52548d", "--"),
    "constant_c4": ("Constant k₁,₆ II", "#268379", "-."),
    "native_ratio": ("York Z/β", "#a46d05", "-"),
    "twice_k16_c1": ("2 × k₁,₆ I", "#126799", "--"),
    "twice_k16_c4": ("2 × k₁,₆ II", "#0b8474", "-."),
    "reduced_python": ("Reduced Python", "#305e92", "--"),
    "logged_lim2": ("Logged amounts", "#175c9e", "-."),
    "pulse_lim2": ("Tier-2 pulses", "#218273", "--"),
}
STYLE = {
    "font.size": 9, "font.family": "DejaVu Sans", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .65,
    "axes.edgecolor": "#a7b7c1", "axes.formatter.use_mathtext": True,
    "axes.unicode_minus": True, "pdf.fonttype": 42, "ps.fonttype": 42,
    "xtick.major.size": 3, "ytick.major.size": 3, "legend.frameon": False,
}
PANELS = {
    "OH_cm3": ("OH", "10⁶ cm⁻³", 1.e-6),
    "HO2star_cm3": ("HO₂*   ·   LIF signal", "10⁹ cm⁻³", 1.e-9),
    "RO2star_cm3": ("RO₂*   ·   LIF signal", "10⁹ cm⁻³", 1.e-9),
    "kOH_s": ("OH reactivity", "s⁻¹", 1),
    "ISOP_ppb": ("Isoprene", "ppbv", 1),
    "PRODUCT_ppb": ("MVK + MACR + ISOPOOH", "ppbv", 1),
    "CO_delta_ppb": ("ΔCO", "ppbv", 1),
    "NO_ppb": ("NO", "pptv", 1.e3),
    "HPALD1_ppb": ("I    HPALD", "pptv", 1.e3), "HPALD4_ppb": ("II    HPALD", "pptv", 1.e3),
    "HPCE1_ppt": ("I    HPCE", "pptv", 1), "HPCE4_ppt": ("II    HPCE", "pptv", 1),
    "Z1_cm3": ("I    Z-δ peroxy", "10⁶ cm⁻³", 1.e-6), "Z4_cm3": ("II    Z-δ peroxy", "10⁶ cm⁻³", 1.e-6),
    "F16_C1": ("I    1,6-H flux", "10⁶ cm⁻³ s⁻¹", 1.e-6),
    "F16_C4": ("II    1,6-H flux", "10⁶ cm⁻³ s⁻¹", 1.e-6),
    "k16_C1_s": ("I    1,6-H rate", "s⁻¹", 1), "k16_C4_s": ("II    1,6-H rate", "s⁻¹", 1),
    "kbulk_C1_s": ("I    Bulk 1,6-H rate", "10⁻³ s⁻¹", 1.e3),
    "kbulk_C4_s": ("II    Bulk 1,6-H rate", "10⁻³ s⁻¹", 1.e3),
    "diHPCARP1_cm3": ("I    di-HPCARP", "10⁵ cm⁻³", 1.e-5),
    "diHPCARP4_cm3": ("II    di-HPCARP", "10⁵ cm⁻³", 1.e-5),
}
SIGNALS = ["OH_cm3", "HO2star_cm3", "RO2star_cm3", "kOH_s", "ISOP_ppb",
           "PRODUCT_ppb", "CO_delta_ppb", "NO_ppb"]
SLABELS = ["OH", "HO₂*", "RO₂*", "kOH", "Isoprene", "Product", "ΔCO"]
PRODUCTS = {"HPALD1_ppb": "HPALD I", "HPALD4_ppb": "HPALD II", "HPCE1_ppt": "HPCE I",
            "HPCE4_ppt": "HPCE II", "MVK_ppb": "MVK", "MACR_ppb": "MACR", "HCHO_ppb": "HCHO",
            "ISOPOOH_ppb": "ISOPOOH", "IEPOX_ppb": "IEPOX", "MGLYOX_ppb": "MGLYOX", "GLYOX_ppb": "GLYOX",
            "ACETOL_ppb": "Acetol", "DHPMEK_ppb": "DHPMEK", "DHPMPAL_ppb": "DHPMPAL"}
COLUMNS = dict(zip(COMPARISONS, SLABELS)) | PRODUCTS
# Tier-2 product panels retain the individual hydroperoxides. The fifth
# isomer enters the MCM proxy and is shown alongside the four major ones.
STABLE = {"CO_delta_ppb": "ΔCO", "PRODUCT_ppb": "Product", "HCHO_ppb": "HCHO",
          "MVK_ppb": "MVK", "MACR_ppb": "MACR", "HPALD1_ppb": "HPALD I",
          "HPALD4_ppb": "HPALD II", "ISOPAOOH_ppb": "ISOPOOH A", "ISOPBOOH_ppb": "ISOPOOH B",
          "ISOPCOOH_ppb": "ISOPOOH C", "ISOPDOOH_ppb": "ISOPOOH D", "ISOP34OOH_ppb": "ISOPOOH 3,4",
          "MGLYOX_ppb": "Methylglyoxal", "GLYOX_ppb": "Glyoxal", "ACETOL_ppb": "Acetol"}
DIVERGING = LinearSegmentedColormap.from_list(
    "change", ["#174c87", "#77b3ce", "#f7f8f6", "#f0ac83", "#aa3421"])


def style(name, i=0):
    return PALETTE.get(name, (name.replace("_", " "), mpl.colormaps["tab10"](i % 10), "-"))


def save(fig, path, book):
    book.savefig(fig, facecolor="white", bbox_inches="tight", pad_inches=.18)
    for fmt in ["png", "pdf"]:
        fig.savefig(path.with_name(path.name + "." + fmt), dpi=190, facecolor="white", bbox_inches="tight", pad_inches=.18)
    plt.close(fig)


def model_pages(series, preferred):
    """Keep the main comparison together and include every other input file."""
    if len(series) <= 6:
        return [list(series)]
    first = [name for name in preferred if name in series] or list(series)[:6]
    pages = [first]
    reference = ["lim2"] if "lim2" in first else []
    others = [name for name in series if name not in first]
    width = 6 - len(reference)
    pages.extend(others[i:i+width] + reference for i in range(0, len(others), width))
    return pages


def time_panels(path, title, caption, keys, models, setup, series, *, book, full_day=False):
    """Show concentrations at their own times. Dots are never interpolated."""
    if not models:
        return
    obs = setup.observations
    measured = not obs.empty
    signals = measured and any(k in COMPARISONS for k in keys)
    utc = "Time (UTC, h)" if measured else "Elapsed time (h)"
    nrows = math.ceil(len(keys) / 2)
    height = 1.65 + nrows * 2.15
    fig, grid = plt.subplots(nrows, 2, figsize=(10.2, height), squeeze=False)
    fig.subplots_adjust(left=.085, right=.985, bottom=.53 / height, top=1 - 1.54 / height,
                        wspace=.23, hspace=.47)
    fig.text(.028, 1-.22/height, title, weight="bold", fontsize=15, va="top")
    fig.text(.028, 1-.50/height, caption, fontsize=9, color=MUTED, va="top")
    legend = []
    if signals:
        legend.append(Line2D([], [], marker="o", markersize=4, color=INK, linestyle="", label="SAPHIR"))
    for i, model in enumerate(models):
        label, color, ls = style(model, i)
        legend.append(Line2D([], [], color=color, linestyle=ls, label=label, lw=2))
    fig.legend(handles=legend, loc="upper left", bbox_to_anchor=(.021, 1-.69/height),
               ncol=4 if len(legend) > 6 else len(legend), fontsize=8.5, columnspacing=1.45, handlelength=2.3)
    start, end = setup.forcing.time_s.iloc[[0, -1]] / 3600.
    if measured:
        first, last = obs.time_s.iloc[[0, -1]] / 3600.
        if not full_day:
            # Include the complete first addition if it precedes the EDF.
            doses = setup.events[setup.events.species == "C5H8"]
            left = first - .145
            if not doses.empty:
                left = min(left, doses.start_s.min()/3600 - .04)
            start, end = max(start, left), min(end, last + .015)
    for idx, (ax, key) in enumerate(zip(grid.flat, keys)):
        label, unit, scale = PANELS.get(key, (key.removeprefix("raw_"), "molecule cm⁻³", 1))
        if key.startswith("raw_"):
            peak = max(series[name].loc[series[name].time_s.between(start*3600, end*3600), key].max()
                       for name in models)
            if peak > 0 and not 0.1 <= peak < 1000:
                exponent = math.floor(math.log10(peak))
                if -300 < exponent < 300:
                    scale = 10.**(-exponent)
                    unit = f"$10^{{{exponent}}}$ cm⁻³"
        ax.text(0, 1.07, f"{ascii_lowercase[idx]}    {label}", weight="bold", fontsize=10, transform=ax.transAxes)
        if measured and full_day:
            ax.axvspan(first, last, color="#eaf3f3", lw=0, zorder=-5)
        for event in setup.events.itertuples():
            origin = event.start_s/3600.
            ax.axvline(origin, color="#99aab3", lw=.9, linestyle=(0, (3, 3)), zorder=-1)
            if event.duration_s:
                ax.axvspan(origin, origin+event.duration_s/3600., color="#b4c6cf", alpha=.28, lw=0, zorder=-2)
        ax.set_xlim(start, end)
        ax.set_ylabel(unit, fontsize=8.5)
        ax.tick_params(labelsize=8.5)
        ax.yaxis.set_major_locator(MaxNLocator(5))
        ax.xaxis.set_major_locator(MaxNLocator(7, integer=end-start >= 5))
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#e1e9ed", lw=.65)
        if idx >= len(keys)-2:
            ax.set_xlabel(utc)
        minimum, maximum = 0., 0.
        for i, name in enumerate(models):
            data = series[name]
            t = data.time_s/3600.
            active = (t >= start) & (t <= end)
            y = data.loc[active, key]*scale
            minimum, maximum = min(minimum, y.min()), max(maximum, y.max())
            _, color, ls = style(name, i)
            fixed_no = key == "NO_ppb" and setup.settings["hold_no"]
            ax.plot(t[active], y, color=INK if fixed_no else color, linestyle="-" if fixed_no else ls,
                    lw=1.8 if name in ("lim2", "lim2-ucc") else 1.22,
                    zorder=4 if name in ("lim2", "lim2-ucc") else 2, alpha=.94)
            if fixed_no:
                ax.text(.98, .04, "Constrained input", transform=ax.transAxes, ha="right", fontsize=8, color=MUTED)
                break
        if measured and key in COMPARISONS:
            y = obs[COMPARISONS[key]]*scale
            minimum, maximum = min(minimum, y.min()), max(maximum, y.max())
            ax.scatter(obs.time_s/3600., y, s=12 if y.count() < 30 else 6, color=INK,
                       linewidths=0, alpha=.9 if y.count() < 30 else .42, zorder=5)
        span = maximum - minimum
        if span > 0:
            ax.set_ylim(minimum - .05*span if minimum < 0 else 0., maximum + .08*span)
        else:
            ax.set_ylim(0, 1)
            ax.text(.5, .47, "Zero throughout", color=MUTED, ha="center", transform=ax.transAxes)
    if len(keys) % 2:
        grid.flat[-1].set_visible(False)
    save(fig, path, book)


def compact(v, precision):
    if not np.isfinite(v):
        return "—"
    if abs(v) < 0.5 * 10**(-precision):
        return "0"
    digits = min(precision, max(0, 2 - int(math.floor(math.log10(abs(v))))))
    return f"{v:+.{digits}f}".replace("-", "−")


def response_map(path, title, caption, df, *, book, linear=False, precision=2):
    if df.empty:
        return
    data = df.to_numpy(dtype=float)
    bound = max(float(np.max(np.abs(data[np.isfinite(data)]), initial=0.)), .01)
    norm = Normalize(-bound, bound) if linear else SymLogNorm(max(bound*.003, .0001), vmin=-bound, vmax=bound)
    fig, ax = plt.subplots(figsize=(max(8.7, 2.75+.68*len(df.columns)), 1.7+.36*len(df)))
    ax.imshow(np.ma.masked_invalid(data), aspect="auto", cmap=DIVERGING, norm=norm)
    ax.set_facecolor("#e8eaeb")
    ax.set_yticks(range(len(df)), df.index, fontsize=9)
    ax.set_xticks(range(len(df.columns)), df.columns, rotation=35, ha="left",
                  rotation_mode="anchor", fontsize=9)
    ax.tick_params(top=True, labeltop=True, bottom=False, labelbottom=False, length=0, pad=5)
    for edge in ax.spines.values():
        edge.set_visible(False)
    for x in range(len(df.columns)-1):
        ax.axvline(x+.5, color="white", lw=1.1)
    for y in range(len(df)-1):
        ax.axhline(y+.5, color="white", lw=1.1)
    for (r, c), v in np.ndenumerate(data):
        dark = np.isfinite(v) and abs(norm(v)-.5) > .32
        ax.text(c, r, compact(v, precision), ha="center", va="center",
                color="white" if dark else INK, fontsize=8.1)
    ax.set_title(title, fontsize=14, loc="left", weight="bold", pad=18)
    ax.text(0, -.30/len(df), caption, fontsize=9, color=MUTED,
            ha="left", va="top", transform=ax.transAxes)
    save(fig, path, book)


def local_bars(dest, model, s, book):
    """Tier-2 style comparison of the two arms on the same product scale."""
    for kind, stem, title, unit in [
            ("rate_1pct", "hshift", "First-generation 1,6-H shifts", "+1% in the selected rate"),
            ("branch_1pp", "branching", "HPALD branching", "+1 percentage point in α")]:
        rows = s[s.kind == kind]
        if rows.empty:
            continue
        data = rows.pivot(index="metric", columns="parameter", values="response_pct").reindex(STABLE)
        fig, ax = plt.subplots(figsize=(9.0, 6.6))
        fig.subplots_adjust(left=.18, right=.97, top=.80, bottom=.12)
        fig.text(.045, .95, f"{style(model)[0]}    ·    {title}", weight="bold", fontsize=15, va="top")
        fig.text(.045, .895, f"Centred response of the mean to {unit}. Each case is varied separately.",
                 color=MUTED, va="top")
        y = np.arange(len(data))
        for case, key, delta, color in [("Case I   ·   1-OH", "C1", -.18, WARM),
                                        ("Case II   ·   4-OH", "C4", .18, "#21619c")]:
            cols = [col for col in data if col.endswith(key)]
            if cols:
                ax.barh(y+delta, data[cols[0]], height=.33, label=case, color=color)
        ax.set_yticks(y, STABLE.values())
        ax.set_ylim(len(y)-.45, -.55)
        ax.axvline(0, color=INK, lw=.8)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#e1e9ed", lw=.65)
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        ax.set_xlabel("Change in mean mixing ratio (%)", labelpad=8)
        ax.legend(ncol=2, loc="lower left", bbox_to_anchor=(0, 1))
        save(fig, dest / f"{model}_{stem}", book)


def product_matrix(dest, model, s, book):
    selected = {
        "k16_C1": "1,6-H I", "k16_C4": "1,6-H II", "alpha_C1": "α I +10 pp", "alpha_C4": "α II +10 pp",
        "diHPCARP_shift": "di-HPCARP", "JHPALD": "HPALD light", "MVK_MACR_HC4_OH": "MVK + MACR + HC4",
        "ISOPOOH_OH": "ISOPOOH + OH", "IEPOX_OH": "IEPOX + OH", "later_carbonyl_OH": "Later carbonyls",
        "later_photolysis": "Later photolysis", "HCHO_OH": "HCHO + OH"}
    rows = s[s.kind.isin(["factor", "branch"]) & s.parameter.isin(selected)]
    columns = [name for name in selected if name in rows.parameter.values]
    matrix = rows.pivot(index="metric", columns="parameter", values="response_pct")
    matrix = matrix.reindex(index=STABLE, columns=columns).rename(columns=selected, index=STABLE)
    response_map(dest / f"{model}_product_sensitivity", f"{style(model)[0]}    ·    Product sensitivities (%)",
                 "Each rate doubles. Each α increases by 10 percentage points. Values show changes in the mean mixing ratio.",
                 matrix, book=book, precision=2)


def sensitivity_fit(folder, model, book, study_source, setup, reference):
    """Separate modeled concentration changes from changes in observed error."""
    scores = folder / "sensitivity_scores.csv"
    if not scores.is_file():
        return
    data = pd.read_csv(scores)
    data = data[(data.model == model) & (data.side == "trial")].copy()
    if data.empty:
        return
    dest = folder / "plots"
    label = style(model)[0]
    names = {"k16": "1,6-H shift", "Keq": "Z/β equilibrium", "capture": "Capture", "JHPALD": "HPALD light",
             "HPALD_OH": "HPALD + OH", "HPALD_from_alpha": "HPALD from α", "HPCE_from_gamma": "γ5",
             "alpha": "α", "diHPCARP_shift": "di-HPCARP shift"}
    def row_label(row):
        key = row.parameter
        side = ""
        if key.endswith(("_C1", "_C4")):
            side = " I" if key.endswith("C1") else " II"
            key = key[:-3]
        action = names.get(key, key.replace("_"," ")) + side
        if row.kind == "factor":
            return action + "  ×2"
        if row.kind == "wall":
            return f"HCHO wall  {row.trial_input:g} ppbv/h"
        return f"{action}  {row.trial_input*100:g}%"
    data["change"] = [row_label(row) for row in data.itertuples()]
    matrix = data.pivot(index="change", columns="metric", values="delta_nmae_pp")
    matrix = matrix.reindex(index=data.change.unique(), columns=list(COMPARISONS))
    matrix.columns = SLABELS
    response_map(dest/f"{model}_fit", f"{label}    ·    Change in error against SAPHIR",
                 "Change in NMAE in percentage points. Blue means smaller error and red means larger error. Each column uses its own samples.",
                 matrix, book=book, precision=3)
    trials = pd.read_csv(study_source / model / "sensitivity_timeseries.csv")
    records = {model: reference[reference.observed == 1]}
    for site in ("C1","C4"):
        trial = trials[(trials.kind == "factor") & (trials.parameter == "k16_"+site)]
        if not trial.empty:
            records["twice_k16_"+site.lower()] = trial
    if len(records)>1:
        time_panels(dest/f"{model}_hshift_traces", f"{label}    ·    Doubling a 1,6-H rate",
                    f"SAPHIR   /   {setup.day}    ·    Each trial changes one case. The other rates and doses stay fixed.",
                    [*list(COMPARISONS)[:4], "ISOP_ppb", "PRODUCT_ppb", "CO_delta_ppb", "HPALD1_ppb"],
                    list(records), setup, records, book=book)


def sensitivity_plots(folder, model, book, study_source, setup, reference):
    s = pd.read_csv(study_source / model / "sensitivity.csv")
    dest = folder / "plots"
    label = style(model)[0]
    local_bars(dest, model, s, book)
    product_matrix(dest, model, s, book)
    sensitivity_fit(folder, model, book, study_source, setup, reference)
    heatmap = partial(response_map, book=book)
    def pivot(rows, cols):
        return rows.pivot(index="parameter", columns="metric", values="response_pct").reindex(
            index=rows.parameter.unique(), columns=cols.keys()).rename(columns=cols)

    centered = s[s.kind.isin(["rate_1pct", "branch_1pp"])]
    if not centered.empty:
        table = pivot(centered, COLUMNS).rename(index={"k16_C1": "I   k₁,₆  +1%", "k16_C4": "II   k₁,₆  +1%",
                                                      "alpha_C1": "I   α  +1 point", "alpha_C4": "II   α  +1 point"})
        heatmap(dest / f"{model}_local", f"{label}    ·    Local sensitivities (%)",
                     "Centred response of the mean to ±1% in k₁,₆ or ±0.01 in α.  The γ fraction compensates for α.  A dash marks an undefined ratio.",
                     table, precision=3)
    doubled = s[s.kind == "factor"]
    table = pivot(doubled, COLUMNS)
    table.index = [p.replace("_", " ").replace("C1", "I").replace("C4", "II") for p in table.index]
    heatmap(dest / f"{model}_doubling", f"{label}    ·    Rate doubling (%)",
                 "Each row doubles one rate or group. Positive values indicate more of the column quantity. Chamber forcing and doses stay fixed.",
                 table)
    branches = s[s.kind.isin(["branch", "yield"])]
    if not branches.empty:
        names = {}
        for row in branches.drop_duplicates("parameter").itertuples():
            site = "I" if row.parameter.endswith("C1") else "II"
            target = "α" if row.kind == "branch" else "HPALD from α"
            names[row.parameter] = f"{site}   {target}   {100*row.reference_input:g} → {100*row.high_input:g}%"
        outputs = dict(zip(COMPARISONS, SLABELS)) | {
            key: label for key, label in PRODUCTS.items() if key.startswith(("HPALD", "HPCE"))}
        heatmap(dest / f"{model}_yields", f"{label}    ·    Branching and HPALD yields (%)",
                "Each row changes one probability. An increase in α reduces γ by the same amount. Cells show changes in mean signals.",
                pivot(branches, outputs).rename(index=names), precision=3)
    gamma = s[s.kind.str.startswith("gamma5_") & s.metric.isin(COMPARISONS)].copy()
    if not gamma.empty:
        gamma["parameter"] = [
            ("I" if row.parameter.endswith("C1") else "II") +
            f"    {100*row.high_input:g}%" + ("   (Fig. 3)" if row.kind.endswith("estimate") else "")
            for row in gamma.itertuples()]
        table = pivot(gamma, dict(zip(COMPARISONS, SLABELS)))
        heatmap(dest / f"{model}_gamma5", f"{label}    ·    Sensitivity to γ5 (%)",
                     "Each row sets the HPCE yield within one γ branch. Cells show the change in the mean signal (%).",
                     table, precision=4)
    walls = s[s.kind == "wall"].copy()
    walls["parameter"] = walls.high_input.map(lambda value: f"{value:.2f} ppbv h⁻¹")
    heatmap(dest / f"{model}_wall", f"{label}    ·    HCHO wall source (%)",
                 "Source at J(NO₂) = 0.005 s⁻¹. Each cell gives the change in the mean relative to the configured source.",
                 pivot(walls, dict(zip(COMPARISONS, SLABELS)) | {"HCHO_ppb": "HCHO"}))


def plot_run(folder, setup, series, scores, studies, study_source=None):
    with mpl.rc_context(STYLE), PdfPages(folder / "figures.pdf", metadata={"Title": "Kiste chamber study"}) as book:
        panels = partial(time_panels, book=book)
        dest = folder / "plots"
        dest.mkdir(exist_ok=True)

        def all_models(stem, title, note, keys, preferred):
            pages = model_pages(series, preferred)
            for i, group in enumerate(pages, start=1):
                suffix = "" if i == 1 else f"_group_{i}"
                page = "" if len(pages) == 1 else f"    ·    {i} of {len(pages)}"
                panels(dest / (stem + suffix), title + page, note, keys, group, setup, series)

        measured = not setup.observations.empty
        caption = (f"SAPHIR   /   {setup.day}   /   Mean NO {setup.observations.M_NO.mean()*1000:.0f} pptv"
                   if measured else "Box simulation")
        if not setup.events.empty:
            caption += "      ·      Dashed vertical lines mark injection starts."
        original = [n for n in ["mcm", "novelli_mcm", "m0", "m1", "m2", "m3", "lim2"] if n in series]
        updated = [n for n in ["mcm", "lim1", "caltech", "m3", "tier2_branching", "lim2"] if n in series]
        if len(series) <= 6:
            original, updated = list(series), []
        primary = original or list(series)[:6]
        panels(dest/"kinetics", "Isoprene oxidation in the chamber", caption, SIGNALS, primary, setup, series)
        if updated:
            panels(dest/"branching", "Isomerization and product branching", caption,
                        SIGNALS, updated, setup, series)
        leuven = ["m2", "m3", "lim1", "lim2"]
        if set(leuven) <= set(series) and set(primary) != set(leuven):
            panels(dest/"leuven", "Leuven Isoprene Mechanism and Novelli models",
                   caption, SIGNALS, leuven, setup, series)
        if {"m3", "lim1", "lim2_rcc", "lim2"} <= set(series):
            panels(dest/"lim2_comparison", "Case II kinetics in the two Leuven models",
                   caption, SIGNALS, ["m3", "lim1", "lim2_rcc", "lim2"], setup, series)
        other = [n for n in series if n not in primary + updated]
        for i in range(0, len(other), 5):
            models = other[i:i+5] + (["lim2"] if "lim2" in primary+updated else [])
            panels(dest/f"controls_{i//5+1}", "Additional mechanisms", caption, SIGNALS, models, setup, series)
        details = [n for n in ["lim1", "lim2_shift", "lim2_no_hpce", "lim2_fig3", "lim2_rcc", "lim2_ucc", "lim2"] if n in series]
        if not details or len(series) <= 6:
            details = primary
        all_models("products", "Case I (1-OH) and Case II (4-OH)",
                    "Model predictions    ·    HPCE is the γ5 product. Each panel has its own vertical scale.",
                    ["Z1_cm3", "Z4_cm3", "diHPCARP1_cm3", "diHPCARP4_cm3", "HPALD1_ppb", "HPALD4_ppb",
                     "HPCE1_ppt", "HPCE4_ppt"], details)
        all_models("rates", "From Z-δ peroxy to the 1,6-H shift",
                    "Rates per Z isomer, rates per family and reaction fluxes    ·    I is 1-OH and II is 4-OH.",
                    ["k16_C1_s", "k16_C4_s", "kbulk_C1_s", "kbulk_C4_s", "F16_C1", "F16_C4"],
                    updated or primary)
        if measured:
            panels(dest/"full_day", "Chamber timeline",
                        "The shaded period has measured forcing. Outside this window the conditions are extrapolated.",
                        SIGNALS, updated or primary, setup, series, full_day=True)
        if setup.species != ["all"]:
            for i in range(0, len(setup.species), 8):
                selected = ["raw_" + key for key in setup.species[i:i+8]]
                all_models(f"species_{i//8+1}", "Selected species", caption, selected, updated or primary)
        if not scores.empty:
            table = scores.pivot(index="model", columns="metric", values="ratio").reindex(
                index=list(series), columns=list(COMPARISONS))
            table.index = [style(n)[0] for n in table.index]
            table.columns = SLABELS
            response_map(dest/"bias", "Mean bias relative to SAPHIR (%)",
                         "Matched observations only. Product = MVK + MACR + ISOPOOH. Red indicates overprediction.",
                         100*(table-1), book=book, linear=True, precision=1)
            windows = folder / "injection_scores.csv"
            if windows.is_file():
                split = pd.read_csv(windows)
                chosen = [n for n in ["mcm", *leuven] if n in series] if len(series) > 6 else list(series)
                chosen = chosen or primary
                by_dose = split.pivot(index=["injection", "model"], columns="metric", values="ratio")
                order = [(i, n) for i in split.injection.unique() for n in chosen if (i, n) in by_dose.index]
                by_dose = by_dose.reindex(index=order, columns=list(COMPARISONS))
                by_dose.index = [f"{i}   ·   {style(n)[0]}" for i, n in by_dose.index]
                by_dose.columns = SLABELS
                response_map(dest/"injections", "Mean bias after each isoprene addition (%)",
                             "The interval ends at the next addition or the last sample. Earlier products remain in the chamber.",
                             100*(by_dose-1), book=book, linear=True, precision=1)
        for name in studies:
            sensitivity_plots(folder, name, book, study_source or folder, setup, series[name])
