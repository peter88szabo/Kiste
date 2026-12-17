"""Compare perturbing the Z-δ shift with altering its available population."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from kiste_io import COMPARISONS
from plotting.chamber import INK, MUTED, WARM


def paired_response(baseline, changed_rate, changed_equilibrium):
    """Cosine and relative Euclidean mismatch of two response vectors."""
    rate = np.asarray(changed_rate) - np.asarray(baseline)
    equilibrium = np.asarray(changed_equilibrium) - np.asarray(baseline)
    a, b = np.linalg.norm(rate), np.linalg.norm(equilibrium)
    if rate.ndim != 1 or rate.shape != equilibrium.shape or not rate.size:
        raise ValueError("Provide two response traces at the same nonempty set of sample times")
    return dict(n=len(rate), rate_rms=a/np.sqrt(len(rate)), equilibrium_rms=b/np.sqrt(len(rate)),
                cosine=float(np.clip(rate @ equilibrium/(a*b), -1, 1)) if a*b else np.nan,
                mismatch_pct=100*np.linalg.norm(rate - equilibrium)/a if a else np.nan)


def shift_exchange(root, setup):
    """Plot all times and report vector differences at original instrument times."""
    dest = root/"reports"
    obs = setup.observations.set_index("time_s")
    rows = []
    fig, axes = plt.subplots(2, 2, figsize=(9.3, 7.0), sharex=True)
    fig.subplots_adjust(left=.085, right=.985, bottom=.125, top=.80, hspace=.36, wspace=.23)
    fig.text(.045, .963, "LIM2    ·    Shift rate and Z/β equilibrium", weight="bold", color=INK, fontsize=15, va="top")
    fig.text(.045, .906, "Change from baseline at each minute as a percentage of the baseline window mean.",
             color=MUTED, fontsize=10)
    for model in ("lim1", "lim2"):
        folder = root/"study"/model
        base = pd.read_csv(folder/"timeseries.csv").set_index("time_s").loc[obs.index]
        trace = pd.read_csv(folder/"sensitivity_timeseries.csv").query("kind == 'factor'")
        for col, (case, site) in enumerate([("Case I", "C1"), ("Case II", "C4")]):
            rate, eq = [trace[trace.parameter == key+"_"+site].set_index("time_s").loc[obs.index]
                        for key in ("k16", "Keq")]
            for metric, source in COMPARISONS.items():
                valid = np.isfinite(obs[source])
                if not valid.any():
                    continue
                values = paired_response(*(df.loc[valid, metric] for df in (base, rate, eq)))
                rows.append(dict(model=model, site=site, metric=metric, **values))
            if model != "lim2":
                continue
            for row, (metric, label) in enumerate([("OH_cm3", "OH"), ("PRODUCT_ppb", "MVK + MACR + ISOPOOH")]):
                ax = axes[row, col]
                time = obs.index/3600
                scale = 100/base[metric].mean()
                for event in setup.events.itertuples():
                    ax.axvline(event.start_s/3600, lw=.9, ls=":", color="#7395a6", zorder=1)
                ax.axhline(0, lw=.7, color=MUTED, alpha=.5, zorder=1)
                ax.plot(time, (rate[metric] - base[metric])*scale, color=WARM, lw=2.3, label="Double 1,6-H rate")
                ax.plot(time, (eq[metric] - base[metric])*scale, color="#154f86", ls="--", lw=1.35,
                        label="Double Z/β ratio")
                ax.grid(axis="y", alpha=.28, lw=.55)
                ax.set_xlim(min(time.min(), setup.events.start_s.min()/3600), time.max())
                ax.set_title(case+"    /    "+label, fontsize=10.4, weight="bold", color=INK, loc="left", pad=8)
                if not col:
                    ax.set_ylabel("Response (%)")
                if row:
                    ax.set_xlabel("Time (UTC, h)")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(.035,.887),
               ncol=2, frameon=False, handlelength=3, fontsize=10)
    fig.text(.045,.018, "Each run changes one parameter in one family. Vertical lines mark injection starts.",
             color=MUTED, fontsize=9)
    fig.savefig(dest/"shift_exchange.png", dpi=210)
    fig.savefig(dest/"shift_exchange.pdf")
    plt.close(fig)
    df = pd.DataFrame(rows)
    df.to_csv(dest/"shift_exchange.csv", index=False)
    return df
