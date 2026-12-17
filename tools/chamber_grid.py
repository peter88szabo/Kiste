"""Check model rankings under common isoprene and effective HONO inputs.

The 25 points are deterministic sensitivity cases. Their spacing is a design
choice, with no uncertainty distribution or parameter fit attached.
"""
import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

from kiste import ROOT
from kiste_io import load_config, prepare
from tools.effect_design import REFERENCES, TARGETS, MODELS
from tools.run_effects import CONFIG, SIGNALS, simulate

NAMES = (*REFERENCES, *TARGETS, "m0", "m0_normalized")
FRACTIONS = (0., .25, .50, .75, 1.)
SCALES = (.50, .75, 1., 1.25, 1.50)


def inputs(base, fraction, scale):
    """Mix the inferred and nominal amounts event by event at fixed timing."""
    if not 0 <= fraction <= 1 or scale <= 0:
        raise ValueError("Check interpolation fraction and HONO multiplier")
    events = base.events.copy()
    events["amount_ppb"] = (1-fraction)*events.nominal_ppb + fraction*events.amount_ppb
    return replace(base, events=events, settings=dict(base.settings, hono_cm3=base.settings["hono_cm3"]*scale))


def run(exe, out, jobs, cache, edf=None):
    if jobs < 1:
        raise ValueError("jobs must be positive")
    cfg = load_config(CONFIG)
    cfg["doses"] = "koh"
    base = prepare(cfg, CONFIG.parent, edf)
    models = {n: (MODELS / f"{n}.nml").read_text() for n in NAMES}
    rows = []
    for fraction in FRACTIONS:
        for scale in SCALES:
            setting = inputs(base, fraction, scale)
            print(f"Fraction inferred {fraction:g}, HONO multiplier {scale:g}", flush=True)
            data = simulate(models, setting, exe, jobs, cache)
            rows.append(data.assign(inferred_fraction=fraction, hono_scale=scale,
                                    total_ppb=setting.events.amount_ppb.sum()))
    out.mkdir(exist_ok=True, parents=True)
    order = ["inferred_fraction", "hono_scale", "total_ppb", "model",
             *["err_"+s for s in SIGNALS.values()], "err_OH_late",
             *["ratio_"+s for s in SIGNALS.values()], "F16_I", "F16_II"]
    pd.concat(rows, ignore_index=True)[order].to_csv(out/"chamber_grid.csv", index=False, float_format="%.14g")


def check(out, runs):
    grid = pd.read_csv(out/"chamber_grid.csv").set_index(["inferred_fraction", "hono_scale", "model"]).sort_index()
    all_points = pd.MultiIndex.from_product([FRACTIONS, SCALES, NAMES], names=grid.index.names)
    pd.testing.assert_index_equal(grid.index, all_points.sort_values())
    if not np.isfinite(grid.to_numpy()).all():
        raise ValueError("Non-finite grid response")
    amounts = grid.total_ppb.to_numpy().reshape(len(FRACTIONS), -1)
    np.testing.assert_allclose(amounts[0], 12.30)
    for fraction, values in zip(FRACTIONS, amounts):
        np.testing.assert_allclose(values, (1-fraction)*12.30+fraction*amounts[-1,0])
    cols = grid.columns.drop("total_ppb")
    for f, dose in [(0., "logged"), (1., "koh")]:
        pd.testing.assert_frame_equal(grid.loc[f, 1.][cols], runs.loc[10, dose].sort_index().loc[sorted(NAMES), cols],
                                      rtol=2.e-10, atol=1.e-12)
    print(f"Checked the {len(grid)} model and chamber combinations, including both base schedules.")
    return grid


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT/"results/effects")
    parser.add_argument("--exe", type=Path, default=ROOT/"build/kiste")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--cache", type=Path, default=ROOT/"build/effects")
    parser.add_argument("--edf", type=Path)
    args = parser.parse_args()
    run(args.exe.resolve(), args.out, args.jobs, args.cache, args.edf)
