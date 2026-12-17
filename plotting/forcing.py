"""Diagnostics of delivery, effective HONO and Eq. 2 OH regeneration."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from kiste import saved_inputs
from plotting.chamber import INK, MUTED, PALETTE
from tools.forcing_trials import TRIALS


def check_trial(root, baseline, run, key, value):
    """Check that the trial changes just the stated input."""
    current = saved_inputs(root/run)
    expected_events = baseline.events.copy()
    expected_settings = baseline.settings.copy()
    if key == "hono_scale":
        expected_settings["hono_cm3"] *= value
    else:
        expected_events.loc[expected_events.species == "C5H8", "duration_s"] = value
    if not expected_settings == current.settings or not expected_events.equals(current.events):
        raise ValueError(f"{run} has different doses or forcing assumptions. Repeat the common input scans.")


def forcing_effects(root, scores):
    """Show sensitivities to inputs held common between mechanisms."""
    if not set(TRIALS) <= set(scores):
        return None
    setup = saved_inputs(root/"study")
    baseline = scores["study"].set_index(["model", "metric"]).nmae
    rows = []
    for key, reference in [("hono_scale", 1.), ("duration_s", 120)]:
        cases = [(v, run) for run, (param, v) in TRIALS.items() if param == key] + [(reference, "study")]
        for value, run in sorted(cases):
            if run != "study":
                check_trial(root, setup, run, key, value)
            for record in scores[run].itertuples():
                if record.model not in ("lim1", "lim2"):
                    continue
                rows.append(dict(scan=key, value=value, run=run, model=record.model, metric=record.metric,
                                 n=record.n, ratio=record.ratio, nmae=record.nmae,
                                 delta_nmae_pp=100*(record.nmae - baseline.at[(record.model, record.metric)])))
    data = pd.DataFrame(rows)
    dest = root/"reports"
    data.to_csv(dest/"forcing_sensitivity.csv", index=False)
    fig, grid = plt.subplots(3, 2, figsize=(9.3, 8.5), sharex="col")
    fig.subplots_adjust(left=.085, right=.985, bottom=.105, top=.825, hspace=.36, wspace=.21)
    fig.text(.045, .963, "Chamber inputs    ·    Changes in measured error", color=INK, fontsize=15,
             weight="bold", va="top")
    fig.text(.045, .91, "Relative to each model’s reference run. Negative values mean a smaller error.",
             color=MUTED, fontsize=10)
    labels = [("hono_scale", "Effective HONO (× reference)", 1.), ("duration_s", "Feed duration (s)", 120)]
    for col, (key, xlabel, ref) in enumerate(labels):
        for row, (metric, label) in enumerate([("OH_cm3", "OH"), ("kOH_s", "OH reactivity"),
                                              ("PRODUCT_ppb", "MVK + MACR + ISOPOOH")]):
            ax = grid[row, col]
            ax.axhline(0, color=MUTED, lw=.7, zorder=1)
            ax.axvline(ref, color=MUTED, lw=.85, ls=":", zorder=1)
            for name in ("lim1", "lim2"):
                sub = data[(data.model == name) & (data.scan == key) & (data.metric == metric)]
                lab, color, ls = PALETTE[name]
                ax.plot(sub.value, sub.delta_nmae_pp, color=color, ls=ls, lw=1.65,
                        marker="o" if name == "lim2" else "s", label=lab, markersize=4.5)
            ax.set_title(label, fontsize=10.4, weight="bold", color=INK, loc="left", pad=6)
            ax.set_xticks(sub.value)
            ax.grid(axis="y", alpha=.28, lw=.55)
            if not col:
                ax.set_ylabel("Δ NMAE (pp)")
            if row == 2:
                ax.set_xlabel(xlabel)
    fig.legend(*grid[0, 0].get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(.035,.902),
               ncol=2, frameon=False, handlelength=3, fontsize=10)
    fig.text(.045,.018, "All additions start at the logged times. A 0 s feed is a pulse. Axis ranges vary by panel.",
             color=MUTED, fontsize=9)
    fig.savefig(dest/"forcing_sensitivity.png", dpi=210)
    fig.savefig(dest/"forcing_sensitivity.pdf")
    plt.close(fig)
    return data


def regeneration(root, scores):
    """Compare Eq. 2 using observed or modelled OH loss and one shared primary source."""
    selected = ["mcm", "novelli_mcm", "m2", "m3", "lim1", "lim2"]
    rows = []
    for run in ("study", "logged", "day18", "day19", *TRIALS):
        if run not in scores:
            continue
        setup = saved_inputs(root/run)
        obs = setup.observations.set_index("time_s")
        current = None
        for model in selected:
            if model not in set(scores[run].model):
                continue
            sim = pd.read_csv(root/run/model/"timeseries.csv").set_index("time_s").loc[obs.index]
            # With prescribed HONO and ozone all models share the same primary source.
            if current is None:
                current = sim.OH_primary
            elif not np.allclose(current, sim.OH_primary, rtol=1.e-10, atol=1.e-9):
                raise ValueError(f"{run} needs a common primary source for the Eq. 2 comparison")
            take = (obs.OH_LIF > 0) & (obs.M_KOH > 0) & (sim.JNO2_s > 0)
            take &= (sim.OH_cm3 > 0) & (sim.kOH_s > 0)
            if not take.any():
                continue
            measured_loss = (obs.OH_LIF*obs.M_KOH)[take]
            model_loss = (sim.OH_cm3*sim.kOH_s)[take]
            primary = current[take]
            proxy = 1-primary/measured_loss
            re = sim.OH_regeneration[take]
            if not np.allclose(re, 1-primary/model_loss, rtol=1.e-9, atol=1.e-10):
                raise ValueError("Check OH regeneration units")
            rows.append(dict(run=run, day=setup.day, model=model, n=take.sum(),
                             mean_NO_ppb=obs.M_NO[take].mean(), HONO_cm3=setup.settings["hono_cm3"],
                             primary_cm3_s=primary.mean(), obs_loss_cm3_s=measured_loss.mean(),
                             model_loss_cm3_s=model_loss.mean(), proxy_median=proxy.median(),
                             proxy_q25=proxy.quantile(.25), proxy_q75=proxy.quantile(.75),
                             model_median=re.median(), model_q25=re.quantile(.25), model_q75=re.quantile(.75),
                             proxy_pooled=1-primary.sum()/measured_loss.sum(),
                             model_pooled=1-primary.sum()/model_loss.sum()))
    data = pd.DataFrame(rows)
    data.to_csv(root/"reports/oh_regeneration.csv", index=False)
    return data
