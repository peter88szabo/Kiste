"""Vector figures for the LaTeX analysis. Inputs are aggregate tables only."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

INK, BLUE, TEAL, ORANGE = "#15334A", "#386798", "#00776F", "#BD451B"
GRID, LIGHT = "#DDE6EB", "#EAF3F3"
STYLE = {"font.size": 8.5, "axes.labelcolor": INK, "axes.titlecolor": INK, "axes.titleweight": "bold",
         "axes.titlesize": 9.3, "text.color": INK, "xtick.color": INK, "ytick.color": INK,
         "axes.axisbelow": True, "pdf.fonttype": 42, "xtick.labelsize": 8, "ytick.labelsize": 8.5,
         **{"axes.spines." + side: False for side in ("top", "bottom", "left", "right")}}


def panel(ax, names, title, limits, ticks, first):
    ax.set(ylim=(len(names) - .5, -.5), xlim=limits, xticks=ticks)
    ax.set_yticks(range(len(names)), labels=names if first else [""] * len(names))
    ax.set_title(title, loc="left", pad=9)
    ax.tick_params(length=0, pad=5)
    ax.grid(axis="x", color=GRID, lw=.65)


def save(fig, folder, name):
    fig.savefig(folder / (name + ".pdf"), metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(folder / (name + ".png"), dpi=200)
    plt.close(fig)


def key(fig, labels, colors, shapes, top):
    handles = [Line2D([], [], lw=0, marker=s, color=c, markersize=5.5) for c, s in zip(colors, shapes)]
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(.52, top), ncol=len(labels),
               borderaxespad=0, handletextpad=.2, frameon=False, columnspacing=1.6)


@plt.rc_context(STYLE)
def overview(folder, fates, primary):
    names = ["M0", "York MCM", "Novelli MCM", "M1", "M2", "M3", "LIM1", "LIM2-RCC", "LIM2-UCC"]
    models = ["m0", "mcm", "novelli_mcm", "m1", "m2", "m3", "lim1", "lim2_rcc", "lim2"]
    fig, axes = plt.subplots(1, 2, figsize=(6.55, 2.55))
    fig.subplots_adjust(left=.18, right=.985, bottom=.13, top=.86, wspace=.135)
    values = (100 * fates.loc[models, "shift_fraction"], primary.loc[models, "OH_cm3"])
    titles = (r"Primary RO$_2$ loss via H shifts (%)", "Mean OH / measured mean")
    for j, ax in enumerate(axes):
        panel(ax, names, titles[j], (-1, 66) if j == 0 else (0., 1.09),
              [0, 20, 40, 60] if j == 0 else [0, .25, .5, .75, 1], j == 0)
        ax.axhspan(6.52, 8.48, color=LIGHT, zorder=-1)
        ax.axvline(50 if j == 0 else 1, ls=(0, (3, 2)), color=TEAL, lw=1.0)
        for i, val in enumerate(values[j]):
            color = {8: ORANGE, 7: TEAL, 6: INK}.get(i, BLUE)
            ax.plot([0, val], [i, i], color=color, alpha=.72, lw=1.45)
            ax.plot(val, i, "o", ms=5, mfc=color, mec="white", mew=.5, clip_on=False)
            ax.annotate(f"{val:.1f}" if j == 0 else f"{val:.3f}", (val, i), xytext=(5, 0),
                        textcoords="offset points", va="center", color=color, weight="bold", fontsize=8.2)
    save(fig, folder, "overview")


@plt.rc_context(STYLE)
def tradeoffs(folder, shifts):
    names = [r"$k_{1,6}$, Case I", r"$k_{1,6}$, Case II", "HPALD photolysis",
             "ISOPOOH + OH", "Later photolysis", "Later carbonyls + OH"]
    order = ["k16_C1", "k16_C4", "JHPALD", "ISOPOOH_OH", "later_photolysis", "later_carbonyl_OH"]
    fig, axes = plt.subplots(1, 3, figsize=(6.55, 2.75))
    fig.subplots_adjust(left=.245, right=.98, bottom=.2, top=.78, wspace=.23)
    key(fig, ["Inferred amounts", "Nominal amounts"], [TEAL, ORANGE], ["o", "D"], 1.)
    for j, (ax, metric, title, ticks, limits) in enumerate(zip(
            axes, ["OH_cm3", "ISOP_ppb", "PRODUCT_ppb"], ["OH", "Isoprene", "Product sum"],
            [(-4, -2, 0, 2, 4), (-8, -4, 0, 4, 8), (-5, 0, 5, 10, 15, 20)],
            [(-4.3, 4.3), (-9, 9), (-6.5, 20.5)])):
        panel(ax, names, title, limits, ticks, j == 0)
        ax.axvline(0, color=INK, lw=.9)
        x, y = [s.loc[order, metric].to_numpy() for s in shifts]
        for i, (a, b) in enumerate(zip(x, y)):
            ax.plot([a, b], [i, i], color="#86A1AE", lw=1.3)
        ax.plot(x, np.arange(len(names)), "o", color=TEAL, ms=5.8, mec="white", mew=.45)
        ax.plot(y, np.arange(len(names)), "D", color=ORANGE, ms=4.8, mec="white", mew=.45)
    fig.text(.6, .018, "Change in NMAE from each baseline (percentage points)", ha="center")
    save(fig, folder, "tradeoffs")


@plt.rc_context(STYLE)
def transfer(folder, ratios):
    """Same delivery convention on three separate days."""
    runs = ["day18", "day19", "logged"]
    fig, axes = plt.subplots(1, 3, figsize=(6.55, 2.45))
    fig.subplots_adjust(left=.13, right=.99, bottom=.22, top=.735, wspace=.15)
    key(fig, ["M2", "M3", "LIM1", "LIM2-UCC"], [TEAL, "#815399", BLUE, ORANGE], ["^", "s", "o", "D"], .995)
    for j, (ax, metric, title) in enumerate(zip(axes, ["OH_cm3", "RO2star_cm3", "PRODUCT_ppb"],
                                               ["OH", r"RO$_2^*$", "Product sum"])):
        panel(ax, ["18 July", "19 July", "20 July"], title, (.47, 1.36), [.5, .75, 1, 1.25], j == 0)
        ax.axvline(1, color=INK, lw=.9)
        for i, (model, color, shape) in enumerate(zip(["m2", "m3", "lim1", "lim2"],
                                                     [TEAL, "#815399", BLUE, ORANGE], ["^", "s", "o", "D"])):
            ax.plot([ratios.loc[(run, model), metric] for run in runs], np.arange(3) + .19 * (i-1.5),
                    marker=shape, color=color, ms=4.5, mec="white", mew=.4, lw=0)
    fig.text(.555, .01, "Model / measurement at paired times, nominal doses", ha="center")
    save(fig, folder, "transfer")


@plt.rc_context(STYLE)
def products(folder, formed):
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.55, 2.72))
    fig.subplots_adjust(left=.165, right=.945, bottom=.155, top=.795, wspace=.245)
    names = ["1   ·   I", "1   ·   II", "2   ·   I", "2   ·   II", "3   ·   I", "3   ·   II"]
    panel(a, names, "Gross products (ppbv)", (0, 1.5), [0, .3, .6, .9, 1.2, 1.5], True)
    panel(b, names, "Gross HPCE (pptv)", (-2, 2.2), [-2, -1, 0, 1, 2], False)
    b.set_xticklabels(["0.01", "0.1", "1", "10", "100"])
    b.set_xlabel("Logarithmic scale", fontsize=8.1, labelpad=3.0)
    y = np.arange(6)
    for ax in (a, b):
        ax.axhspan(1.5, 3.5, color=LIGHT, zorder=-1)
    def channel(name):
        return formed[[f"F_{name}_C1_ppb", f"F_{name}_C4_ppb"]].to_numpy().flatten()
    h, d, e = channel("HPALD"), channel("DHP"), 1000 * channel("HPCE")
    a.barh(y, h, color=TEAL, height=.54, label="HPALD")
    a.barh(y, d, left=h, color=BLUE, height=.54, label="di-HPCARP")
    a.barh(y, e/1000, left=h+d, color=ORANGE, height=.54, label="HPCE")
    b.plot(np.log10(e), y, "o", ms=5.0, color=ORANGE)
    for i, v in enumerate(e):
        b.annotate(f"{v:.3f}" if v < 1 else f"{v:.2f}", (np.log10(v), i), xytext=(6, 0),
                   textcoords="offset points", va="center", weight="bold", fontsize=8, color=ORANGE)
    fig.legend(loc="upper center", bbox_to_anchor=(.52, 1.02), ncol=3, frameon=False, handlelength=1.2)
    fig.text(.019, .48, "Window   /   Case", va="center", rotation=90, fontsize=8.3, weight="bold")
    save(fig, folder, "gross_products")
