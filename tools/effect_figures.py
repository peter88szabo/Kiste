"""Figures for the controlled comparisons, using only aggregate results."""
import numpy as np

from tools.paper_figures import BLUE, GRID, INK, LIGHT, ORANGE, STYLE, TEAL, key, panel, plt, save
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

VIOLET, GOLD = "#885A9A", "#DB922A"
MODELS = ["mcm", "novelli_mcm", "m1", "caltech", "m2", "m3", "lim1", "tier2_branching", "lim2_rcc", "lim2"]
NAMES = ["York MCM", "Novelli MCM", "M1", "Caltech rounded", "M2", "M3", "LIM1", "Tier-2 split", "LIM2-RCC", "LIM2-UCC"]
TAGS = ["OH", "HO2", "RO2", "kOH", "isoprene", "products", "CO"]
TITLES = ["OH", r"HO$_2^*$", r"RO$_2^*$", r"$k_{\rm OH}$", "Isoprene", "Products", r"$\Delta$CO"]
DIFF = LinearSegmentedColormap.from_list("change", [TEAL, "#F7FAFA", ORANGE])


def cells(ax, values, vmax, digits=2):
    """Signed errors, with explicit numbers when dark colors saturate."""
    y, x = values.shape
    ax.imshow(values, aspect="auto", interpolation="nearest", cmap=DIFF, norm=Normalize(-vmax, vmax))
    ax.set_xticks(np.arange(-.5, x), minor=True)
    ax.set_yticks(np.arange(-.5, y), minor=True)
    ax.grid(which="minor", color="white", lw=1.5)
    ax.tick_params(which="both", length=0, pad=4)
    for (i, j), val in np.ndenumerate(values):
        color = "white" if abs(val) > .67*vmax else INK
        label = f"{val:+.{digits}f}".replace("-", "−")
        if abs(val) < .5*10**(-digits):
            label = f"{0:.{digits}f}"
        ax.text(j, i, label, ha="center", va="center", fontsize=7.6, color=color)


@plt.rc_context(STYLE)
def ranking(folder, v):
    order = ["m0", "m0_normalized", *MODELS[:-2]]
    labels = ["M0", "M0 normalized", *NAMES[:-2]]
    fig, axes = plt.subplots(2, 1, figsize=(6.55, 5.55))
    fig.subplots_adjust(left=.18, right=.985, bottom=.08, top=.91, hspace=.34)
    for ax, target, title in zip(axes, ["lim2-ucc", "lim2-rcc"], ["LIM2-UCC", "LIM2-RCC"]):
        keys = ["err_"+s for s in TAGS]
        cells(ax, (v.loc[target, keys] - v.loc[order, keys]).to_numpy(), 10.)
        ax.set_yticks(np.arange(len(labels)), labels)
        ax.set_xticks(np.arange(len(keys)), TITLES)
        ax.xaxis.tick_top()
        ax.set_title(title+"  minus each reference", loc="left", pad=5)
    fig.text(.17, .022, "Lower error", ha="left", weight="bold", color=TEAL)
    fig.text(.53, .022, "Change in NMAE (percentage points)", ha="center")
    fig.text(.98, .022, "Higher error", ha="right", weight="bold", color=ORANGE)
    save(fig, folder, "model_differences")


@plt.rc_context(STYLE)
def case_i(folder, data):
    """The same rate and equilibrium substitutions under both 20 July feeds."""
    order = ["previous", "rate_only", "equilibrium_only", "eckart", "sheet3", "sheet4", "constant_K"]
    labels = ["Earlier pair", "Eckart k only", "Reported K only", "LIM2-UCC", "K from Sheet 3",
              "K from Sheet 4", "Constant K"]
    fig, axes = plt.subplots(1, 3, figsize=(6.55, 3.04))
    fig.subplots_adjust(left=.19, right=.985, bottom=.105, top=.805, wspace=.21)
    fields = [("F16_I", "Case I shifts (ppbv)", (1.3, 3.58), [1.5, 2., 2.5, 3., 3.5]),
              ("err_OH", "OH error (%)", (28.5, 37.), [29, 31, 33, 35, 37]),
              ("err_products", "GC sum error (%)", (5, 32), [5, 10, 15, 20, 25, 30])]
    for i, (ax, (column, title, limits, ticks)) in enumerate(zip(axes, fields)):
        panel(ax, labels, title, limits, ticks, i == 0)
        ax.axhspan(2.5, 3.5, color=LIGHT, zorder=-3)
        ax.axhline(3.5, color=GRID, lw=.9)
        for run, color, shape, offset in [("study", TEAL, "o", -.10), ("logged", ORANGE, "D", .10)]:
            v = data.loc[run, "lim2-ucc"].loc[order, column]
            ax.axvline(v.loc["previous"], color=color, lw=.85, ls="--", alpha=.67)
            ax.scatter(v, np.arange(len(order))+offset, marker=shape, color=color, s=22,
                       edgecolor="white", linewidth=.45, zorder=4)
        if i == 0:
            ax.get_yticklabels()[3].set_fontweight("bold")
    key(fig, ["Inferred feeds", "Logged feeds"], [TEAL, ORANGE], ["o", "D"], .997)
    save(fig, folder, "case_i")


@plt.rc_context(STYLE)
def case_i_windows(folder, data):
    """Signed changes in agreement with SAPHIR at each of the three additions."""
    from tools.effect_design import TARGETS
    from tools.run_effects import SIGNALS

    fig, axes = plt.subplots(2, 1, figsize=(6.55, 4.35))
    fig.subplots_adjust(left=.195, right=.985, bottom=.105, top=.885, hspace=.51)
    labels = [f"{model[-3:].upper()}   ·   {n}" for model in TARGETS for n in (1, 2, 3)]
    for ax, dose, title in zip(axes, ["study", "logged"], ["Inferred amounts", "Logged amounts"]):
        matrix = np.array([[data.at[(dose, target, key, n), "delta_nmae_pp"] for key in SIGNALS]
                           for target in TARGETS for n in (1, 2, 3)])
        cells(ax, matrix, 3.)
        ax.axhline(2.5, color=INK, lw=1.1)
        ax.set_yticks(range(len(labels)), labels)
        ax.set_xticks(range(len(TAGS)), TITLES)
        ax.xaxis.tick_top()
        ax.set_title(title, loc="left", pad=5)
        ax.set_ylabel("Model  ·  feed", labelpad=5)
    fig.text(.10, .032, "Lower error", ha="left", weight="bold", color=TEAL)
    fig.text(.545, .032, "Updated minus earlier NMAE (percentage points)", ha="center")
    fig.text(.98, .032, "Higher error", ha="right", weight="bold", color=ORANGE)
    save(fig, folder, "case_i_windows")


@plt.rc_context(STYLE)
def first_shift(folder, effects):
    """Change only the Case II k(T) against the capture-equivalent starting point."""
    order = ["lim1","m1","caltech","m2","m3"]
    labels = ["LIM1","M1","Caltech rounded","M2","M3"]
    data = effects.query("dose=='koh' and component=='shift' and case=='II' and order=='first'")
    data = data.set_index(["target","reference"]).sort_index()
    fig, axes = plt.subplots(2, 1, figsize=(6.55, 3.95))
    fig.subplots_adjust(left=.18, right=.985, bottom=.105, top=.865, hspace=.66)
    for ax, target, title in zip(axes, ["lim2-ucc", "lim2-rcc"], ["UCC", "RCC"]):
        cells(ax, data.loc[target].loc[order,["err_"+s for s in TAGS]].to_numpy(), 4.)
        ax.set_yticks(np.arange(len(labels)), labels)
        ax.set_xticks(np.arange(len(TAGS)), TITLES)
        ax.xaxis.tick_top()
        ax.set_title(title+"  ·  Case II rate only", loc="left", pad=5)
    fig.text(.17, .022, "Lower error", ha="left", weight="bold", color=TEAL)
    fig.text(.53, .022, "Change in NMAE (percentage points)", ha="center")
    fig.text(.98, .022, "Higher error", ha="right", weight="bold", color=ORANGE)
    save(fig, folder, "case2_shift")


@plt.rc_context(STYLE)
def supply(folder, exposure):
    fig, axes = plt.subplots(1, 3, figsize=(6.55, 3.42))
    fig.subplots_adjust(left=.18, right=.984, bottom=.135, top=.79, wspace=.23)
    key(fig, ["Case I  ·  1-OH", "Case II  ·  4-OH"], [TEAL, ORANGE], ["o", "D"], 1.)
    specs = [("K_beta_weighted", 1000, r"Equilibrium $K$ × 10³", (0, 20.5), [0,5,10,15,20]),
             ("Z_over_Zeq", 100, r"Z / expected Z (%)", (0, 109), [0,25,50,75,100]),
             ("F16_grid_ppb", 1, "1,6-H shifts (ppbv)", (0, 3.9), [0,1,2,3])]
    for j, (ax, (column, factor, title, limits, ticks)) in enumerate(zip(axes, specs)):
        panel(ax, NAMES, title, limits, ticks, j == 0)
        ax.axhspan(7.5, 9.5, color=LIGHT, zorder=-1)
        if j == 1:
            ax.axvline(100., color=INK, lw=.75)
        for i, model in enumerate(MODELS):
            pair = exposure.loc[model].loc[["I","II"], column].to_numpy()*factor
            ax.plot(pair, [i-.11, i+.11], color="#91A9B6", lw=1.2)
            ax.plot(pair[0], i-.11, "o", ms=5.5, color=TEAL, mew=.5, mec="white")
            ax.plot(pair[1], i+.11, "D", ms=4.8, color=ORANGE, mew=.5, mec="white")
    save(fig, folder, "isomer_supply")


@plt.rc_context(STYLE)
def contributions(folder, e):
    """Opposing effects can be large despite a small end-to-end difference."""
    factors = ["shift", "equilibrium", "exchange", "partition", "epoxide", "background"]
    titles = [r"$k_{1,6}$", r"$K$", "Other exchange", "α / γ", "γ5", "J and di-HPCARP"]
    colors = [BLUE, "#A45332", "#11988E", VIOLET, GOLD, "#79939C"]
    fig, axes = plt.subplots(2, 2, figsize=(6.55, 5.76))
    fig.subplots_adjust(left=.18, right=.98, bottom=.082, top=.81, wspace=.18, hspace=.39)
    handles = [Patch(color=color) for color in colors]
    handles.append(Line2D([], [], lw=0, marker="D", color=INK, markersize=5))
    fig.legend(handles, [*titles, "Total"], loc="upper center", bbox_to_anchor=(.52, 1.),
               ncol=4, frameon=False, handlelength=1., columnspacing=1.5, handletextpad=.45)
    metrics = [("err_OH", "OH", (-18, 8), [-15, -10, -5, 0, 5]),
               ("err_products", "Product sum", (-62, 18), [-60,-40,-20,0,10])]
    for j, (target, variant) in enumerate(zip(["lim2-ucc", "lim2-rcc"], ["LIM2-UCC", "LIM2-RCC"])):
        for i, (metric, label, limits, ticks) in enumerate(metrics):
            ax = axes[j, i]
            panel(ax, NAMES[:-2], variant+"  ·  "+label, limits, ticks, i == 0)
            matrix = e.loc[target, metric].unstack().loc[MODELS[:-2]].fillna(0.)
            y = np.arange(len(matrix))
            neg, pos = np.zeros(len(y)), np.zeros(len(y))
            for name, color in zip(factors, colors):
                vals = matrix[name].to_numpy()
                ax.barh(y, vals, height=.54, left=np.where(vals < 0, neg, pos), color=color)
                neg += np.minimum(vals, 0)
                pos += np.maximum(vals, 0)
            ax.axvline(0., color=INK, lw=.7)
            ax.plot(matrix.total, y, "D", ms=5, mfc=INK, mec="white", mew=.65)
    fig.text(.57, .013, "Change in NMAE (percentage points)     ·     Negative improves the fit", ha="center")
    save(fig, folder, "contributions")


@plt.rc_context(STYLE)
def budget(folder, channels, obs):
    fig, axes = plt.subplots(1, 2, figsize=(6.55, 3.84))
    fig.subplots_adjust(left=.18, right=.982, bottom=.12, top=.79, wspace=.15)
    y = np.arange(len(MODELS))
    for j, (ax, cols, labels, title, ticks, lim) in enumerate(zip(
            axes, [["OH_photo","OH_DHP","OH_HPCE"], ["GC_MVK_ppb","GC_MACR_ppb","GC_ISOPOOH_ppb"]],
            [["HPALD + hν","di-HPCARP","HPCE"], ["MVK","MACR","ISOPOOH"]],
            ["Selected OH sources (ppbv)", "GC signal (ppbv)"], [[0, 1, 2, 3, 4, 5],[0,.5,1,1.5,2,2.5]],
            [(0, 5.8), (0, 2.75)])):
        panel(ax, NAMES, title, lim, ticks, j == 0)
        left = np.zeros(len(y))
        for name, col, color in zip(labels, cols, [TEAL, BLUE, ORANGE]):
            vals = channels.loc[MODELS, col].to_numpy()
            ax.barh(y, vals, left=left, label=name, color=color, height=.60)
            left += vals
        for i, total in enumerate(left):
            ax.annotate(f"{total:.2f}", (total, i), xytext=(3.,0), textcoords="offset points",
                        fontsize=7.8, va="center", color=INK)
        ax.legend(ncol=3, loc="lower center", bbox_to_anchor=(.5, 1.105), frameon=False,
                  fontsize=7.65, columnspacing=.85, handlelength=.85, handletextpad=.35)
    axes[1].axvline(obs, color=INK, lw=1., ls=(0, (4,2)))
    save(fig, folder, "channel_budget")


@plt.rc_context(STYLE)
def stress(folder, grid):
    fig, axes = plt.subplots(2, 3, figsize=(6.55, 4.68))
    fig.subplots_adjust(left=.116, right=.99, top=.852, bottom=.145, wspace=.12, hspace=.48)
    grid = grid.unstack("model")
    for j, (metric, label, vmax) in enumerate([("err_OH","OH",4.), ("err_products","Product sum",12.)]):
        for i, ref in enumerate(["lim1", "m2", "m3"]):
            ax = axes[j,i]
            v = (grid[metric, "lim2-ucc"]-grid[metric, ref]).unstack("inferred_fraction").sort_index(ascending=False)
            cells(ax, v.to_numpy(), vmax, 1)
            ax.set_title(label+"  ·  "+ref.upper(), loc="left", pad=6, fontsize=9)
            ax.set_xticks(range(len(v.columns)), [f"{100*q:g}" for q in v.columns])
            ax.set_yticks(range(len(v.index)), [f"{q:.2f}" for q in v.index] if i == 0 else [])
    fig.text(.55, .955, "LIM2-UCC minus reference   ·   Change in NMAE (percentage points)",
             ha="center", weight="bold", color=INK, fontsize=9.4)
    fig.text(.016, .5, "Effective HONO multiplier", rotation=90, ha="center", va="center")
    fig.text(.55, .048, "Weight of inferred amounts (%)    ·    0 = nominal, 100 = inferred", ha="center")
    save(fig, folder, "chamber_grid")
