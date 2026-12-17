"""Test the Case II k(T), K(T) pair on M3 with its original direct products.

Only the four completed schedules are analysed. This script reads their
saved trajectories without invoking the solver.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd

from kiste import ROOT, saved_inputs
from tools.effect_design import MODELS, TARGETS
from tools.run_effects import SIGNALS, summarize

PAIRED = ("m3_case2_ucc", "m3_case2_rcc")
CONTROLS = ("m3", *PAIRED, *TARGETS)
SCHEDULES = {"study": "koh", "logged": "logged", "day18": "logged", "day19": "logged"}
ERRORS = ["err_"+s for s in SIGNALS.values()]


def read_profiles(folder):
    """Check that each input matches the current preset before using a saved run."""
    manifest = json.loads((folder/"manifest.json").read_text())
    for m in CONTROLS:
        if (folder/m/"model.nml").read_bytes() != (MODELS/(m+".nml")).read_bytes():
            raise ValueError(f"Stale {m} input in {folder}")
    if manifest["models"] != {m: sha256((MODELS/(m+".nml")).read_bytes()).hexdigest() for m in CONTROLS}:
        raise ValueError(f"Stale model in {folder}")
    setup = saved_inputs(folder)
    series = {m: pd.read_csv(folder/m/"timeseries.csv") for m in CONTROLS}
    return setup, series


def comparison_plot(out, setup, series):
    from plotting.chamber import STYLE, SIGNALS as PANELS, mpl, PdfPages, time_panels
    meta = {"CreationDate":None, "ModDate":None, "Title":"Case II on the M3 background"}
    with mpl.rc_context(STYLE), PdfPages(out/"m3_diagnostics.pdf", metadata=meta) as book:
        for i, method in enumerate(("UCC","RCC")):
            time_panels(out/("m3_case2_"+method.lower()),
                        "Changing the Case II rate and equilibrium on M3",
                        "SAPHIR     ·     20 July 2016     ·     Inferred 120 s feeds     ·     Vertical lines mark injection starts.",
                        PANELS, ["m3", PAIRED[i], TARGETS[i]], setup, series, book=book)


def export(root):
    out = root/"effects"
    out.mkdir(exist_ok=True, parents=True)
    (root/"reports").mkdir(exist_ok=True, parents=True)
    rows, windows = [], []
    for label in SCHEDULES:
        folder = root/"m3_case"/label
        setup, series = read_profiles(folder)
        for model, frame in series.items():
            rows.append(dict(run=label, model=model, **summarize(frame,setup)))
        windows.append(pd.read_csv(folder/"injection_scores.csv").assign(run=label))
        if label == "study":
            comparison_plot(root/"reports",setup,series)

    for filename, frame in [("m3_direct", pd.DataFrame(rows)),
                            ("m3_windows", pd.concat(windows, ignore_index=True))]:
        frame.to_csv(out/(filename+".csv"), index=False, float_format="%.14g")
        print(f"Wrote {len(frame)} rows to {filename}.csv")


def verify(root, runs):
    """Check all paired measurements, the two replacement curves and the product split."""
    folder = root/"effects"
    direct = pd.read_csv(folder/"m3_direct.csv").set_index(["run","model"]).sort_index()
    windows = pd.read_csv(folder/"m3_windows.csv").set_index(["run","model","metric","injection"]).sort_index()
    pd.testing.assert_index_equal(direct.index, pd.MultiIndex.from_product(
        [list(SCHEDULES), CONTROLS], names=direct.index.names).sort_values())
    pd.testing.assert_index_equal(windows.index, pd.MultiIndex.from_product(
        [list(SCHEDULES), CONTROLS, list(SIGNALS), (1,2,3)], names=windows.index.names).sort_values())
    if not np.isfinite(direct.values).all() or not np.isfinite(windows[["n","mae","nmae","ratio"]].values).all():
        raise ValueError("Incomplete M3 control or interval scores")
    standard = pd.read_csv(root/"reports/all_scores.csv").set_index(["run","model","metric"]).sort_index()
    tagged = {"lim2-ucc":"lim2", "lim2-rcc":"lim2_rcc"}
    for run, dose in SCHEDULES.items():
        b = direct.loc[run]
        for m in ["m3",*TARGETS]:
            scores = standard.loc[run,tagged.get(m,m)]
            np.testing.assert_allclose(b.loc[m,ERRORS], 100*scores.loc[list(SIGNALS),"nmae"], rtol=2.e-9)
        for m, target in zip(PAIRED,TARGETS):
            np.testing.assert_allclose(b.loc[m,["k16_I","Keq_I"]], b.loc["m3",["k16_I","Keq_I"]])
            np.testing.assert_allclose(b.loc[m,["k16_II","Keq_II"]], b.loc[target,["k16_II","Keq_II"]])
            for c in ("I","II"):
                np.testing.assert_allclose(b.loc[m,"F_HPALD_"+c]/b.loc[m,"F16_"+c], .75, rtol=1.e-9)
            np.testing.assert_equal(b.loc[m,"F_HPCE"], 0.)
        if run in ("study","logged"):
            for m in ["m3",*TARGETS]:
                np.testing.assert_allclose(b.loc[m,ERRORS], runs.loc[(10,dose,m),ERRORS], rtol=2.e-9)
            # All 20 July samples lie inside the three feed intervals.
            for m in CONTROLS:
                for metric, key in SIGNALS.items():
                    w = windows.loc[run,m,metric]
                    np.testing.assert_allclose(np.average(w.model_mean, weights=w.n), b.loc[m,"mean_"+key])
                    denominator = np.divide(w.mae, w.nmae)
                    err = 100 * (w.mae*w.n).sum() / (denominator*w.n).sum()
                    np.testing.assert_allclose(err, b.loc[m,"err_"+key], rtol=1.e-9)
    if (direct.filter(regex="^residual_").values >= 1.e-8).any():
        raise ValueError("Unclosed shift budget")
    print("Checked 20 M3 comparison trajectories on four schedules and 420 interval scores.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT/"results")
    export(parser.parse_args().out)
