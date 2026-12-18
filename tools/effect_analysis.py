"""Allocate differences between model predictions by averaging replacement orders.

Each reference is first mapped to resolved capture at unchanged product yields.
For each remaining reaction group, average its increment over every ordering
of the groups. Within a two-case group, average the I-first and II-first orders.
These are finite model contrasts. They are not independent statistical effects.
"""
import argparse
from math import comb
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd

from tools.effect_design import (ALPHA, CASES, DOSES, GAMMA5, PAIR, REFERENCES, TARGETS,
                                 design, groups, subsets)
from tools.run_effects import SIGNALS, refine
from tools.chamber_grid import check as check_grid
from tools.m3_diagnostic import verify as check_direct
from tools.case_i import verify as check_case_i

ROOT = Path(__file__).resolve().parents[1]
MODELS = {"lim2-ucc": "lim2", "lim2-rcc": "lim2_rcc"}
OUTPUTS = [*("err_"+s for s in SIGNALS.values()), "err_OH_late",
           "mean_OH", "mean_HO2", "mean_RO2", "mean_products", "mean_CO",
           "F16_I", "F16_II", "F16", "F_HPALD", "F_DHP", "F_HPCE"]


def allocations(names, value):
    """Yield (group, case, order, vector). value(S) returns the selected run."""
    all_on = frozenset(names)
    empty = frozenset()
    first, last = value(empty), value(all_on)
    total = np.zeros_like(first, dtype=float)
    for group in names:
        base = all_on - {group}
        cases = CASES if group in PAIR else ()
        parts = {site: np.zeros_like(total) for site in ("both", *cases)}
        for before in subsets(sorted(base)):
            # Weight = |S|! (n - |S| - 1)! / n!
            weight = 1. / (len(names) * comb(len(base), len(before)))
            a, b = value(before), value(before | {group})
            parts["both"] += weight * (b-a)
            if cases:
                one, two = (value(before | {group+"_"+site}) for site in cases)
                parts["I"] += .5*weight*((one-a) + (b-two))
                parts["II"] += .5*weight*((two-a) + (b-one))
        if cases:
            np.testing.assert_allclose(parts["I"]+parts["II"], parts["both"], atol=2.e-8)
        total += parts["both"]
        for site, part in parts.items():
            first_key = group if site == "both" else group+"_"+site
            last_key = base if site == "both" else base | {group+("_II" if site == "I" else "_I")}
            yield group, site, "first", value(frozenset({first_key})) - first
            yield group, site, "last", last - value(last_key)
            yield group, site, "average", part
    np.testing.assert_allclose(total, last-first, rtol=1.e-10, atol=2.e-8)


def analyze(runs, lookup):
    """All error increments are in percentage points. Other fields use native units."""
    rows, controls, interactions = [], [], []
    for dose in DOSES:
        block = runs.loc[10, dose]
        vectors = {m: v for m, v in zip(block.index, block[OUTPUTS].to_numpy())}
        for target in TARGETS:
            end = vectors[target]
            for ref in REFERENCES:
                def value(active):
                    return vectors[lookup[target, ref, active]]
                def append(group, case, order, change):
                    rows.append(dict(dose=dose, target=target, reference=ref, component=group,
                                     case=case, order=order, **dict(zip(OUTPUTS, change))))
                names = groups(ref)
                start = vectors[ref]
                empty, full = frozenset(), frozenset(names)
                np.testing.assert_allclose(value(full), end, rtol=2.e-10, atol=1.e-10)
                append("capture", "both", "initial", value(empty)-start)
                for item in allocations(names, value):
                    append(*item)
                append("total", "both", "complete", end-start)
                # Cross the two first-generation changes at the final exchange
                # scheme, capture chemistry and background. Keep old K explicit.
                rest = full - {"shift", "equilibrium"}
                neither, k_only, K_only = (value(rest | subset) for subset in
                                          (set(), {"shift"}, {"equilibrium"}))
                for label, vec in (("old_k_old_K", neither), ("new_k_old_K", k_only),
                                   ("old_k_new_K", K_only), ("new_k_new_K", end),
                                   ("interaction", end-k_only-K_only+neither)):
                    interactions.append(dict(dose=dose, target=target, reference=ref, setting=label,
                                             **dict(zip(OUTPUTS, vec))))
            # These additional trials change one assumption around final LIM2.
            # They are not extra terms in the order-averaged sum.
            for (dest, ref, key), model in lookup.items():
                if dest != target or not isinstance(key, str):
                    continue
                controls.append(dict(dose=dose, target=target, reference=ref, test=key,
                                     model=model, **dict(zip(OUTPUTS, vectors[model]-end))))
    return {"effects.csv": pd.DataFrame(rows), "controls.csv": pd.DataFrame(controls),
            "interactions.csv": pd.DataFrame(interactions)}


def verify_switches(table, lookup):
    """Check both families' kinetic profiles and product splits in every hybrid."""
    for i, site in enumerate(CASES):
        names, expected = [], []
        for (target, ref, flags), m in lookup.items():
            if isinstance(flags, str):
                continue  # separate selectivity, exchange and knockout controls

            def on(group):
                return group in flags or group+"_"+site in flags

            alpha = ALPHA[i] if on("partition") else REFERENCES[ref].hpald[i]
            hpce = (1-alpha)*GAMMA5[i] if on("epoxide") else 0.
            names.append(m)
            expected.append([table.at[target if on("shift") else ref, "k16_"+site],
                             table.at[target if on("equilibrium") else ref, "Keq_"+site],
                             alpha, 1-alpha-hpce, hpce, 0.])
        selected = table.loc[names]
        shifts = selected["F16_"+site].to_numpy()
        if (shifts <= 0.).any():
            raise ValueError(f"Missing shift flux for a resolved Case {site} hybrid")
        observed = np.column_stack([selected["k16_"+site], selected["Keq_"+site],
                                    *(selected[g+"_"+site].to_numpy()/shifts
                                      for g in ("F_HPALD", "F_DHP", "F_HPCE", "F_unassigned"))])
        np.testing.assert_allclose(observed, expected, rtol=2.e-9, atol=1.e-10)


def verify(root, runs, models, lookup):
    standard = pd.read_csv(root/"reports/all_scores.csv").set_index(["run", "model", "metric"])
    for step, names in [(10, set(models)), (2, set(refine(lookup)))]:
        for dose, key in zip(DOSES, ["study", "logged"]):
            table = runs.loc[step, dose]
            if not table.index.is_unique or set(table.index) != names:
                raise ValueError(f"Missing or unexpected runs at {step} s, {dose}")
            if step == 10:
                verify_switches(table, lookup)
                for m in [*REFERENCES, *TARGETS, "m0", "m0_normalized"]:
                    for metric, tag in SIGNALS.items():
                        row = standard.loc[key, MODELS.get(m, m), metric]
                        np.testing.assert_allclose(table.loc[m, ["err_"+tag, "ratio_"+tag, "mean_"+tag]],
                                                   [100*row.nmae, row.ratio, row.model_mean], rtol=2.e-10)
                for target in TARGETS:
                    for m in REFERENCES:
                        for site in CASES:
                            v = table.loc[lookup[target, m, "old_hpald_"+site]]
                            old = REFERENCES[m].hpald[CASES.index(site)]
                            new = table.loc[target]
                            np.testing.assert_allclose(v["F_HPALD_"+site]/v["F16_"+site], old, rtol=1.e-8)
                            np.testing.assert_allclose(v["F_HPCE_"+site]/v["F16_"+site],
                                                       new["F_HPCE_"+site]/new["F16_"+site], rtol=1.e-8)
    if not np.isfinite(runs.to_numpy()).all() or runs[["residual_I", "residual_II"]].max().max() >= 1.e-8:
        raise ValueError("Non-finite response or an unclosed product balance")
    if len(runs) != 2*(len(models)+len(refine(lookup))):
        raise ValueError("Unexpected trajectory count")
    index = pd.read_csv(root/"effects/models.csv")
    expected = {(target, ref, flags if isinstance(flags, str) else
                 "+".join(sorted(flags)) or "reference_capture", name)
                for (target, ref, flags), name in lookup.items()}
    if len(index) != len(lookup) or set(index.itertuples(index=False, name=None)) != expected:
        raise ValueError("The published model index does not match the switches")
    zpath = root/"effects/models.zip"
    with ZipFile(zpath) as z:
        if len(z.namelist()) != len(models)+1 or z.read("models.csv") != (root/"effects/models.csv").read_bytes():
            raise ValueError("Model archive and index disagree")
        for model, body in models.items():
            if z.read(model+".nml") != body.encode():
                raise ValueError(f"Stale model in archive: {model}")


def load(root):
    return pd.read_csv(root/"effects/runs.csv").set_index(["step_s", "dose", "model"]).sort_index()


def main(root, check=False):
    runs = load(root)
    models, lookup = design()
    verify(root, runs, models, lookup)
    check_grid(root/"effects", runs)
    check_direct(root, runs)
    check_case_i(root)
    for name, data in analyze(runs, lookup).items():
        path = root/"effects"/name
        if check:
            pd.testing.assert_frame_equal(data, pd.read_csv(path), rtol=2.e-10, atol=2.e-12)
        else:
            data.to_csv(path, index=False, float_format="%.12g")
    print(f"Checked {len(runs)} trajectories, {len(TARGETS)*len(REFERENCES)*len(DOSES)} decompositions, "
          "case sums and paired scores.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT/"results")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    main(args.out, args.check)
