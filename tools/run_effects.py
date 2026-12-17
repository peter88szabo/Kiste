"""Run matched SAPHIR experiments for the LIM2 factor analysis.

Only aggregate responses and model files leave the temporary solver folders.
A temporary checkpoint is specific to the solver, inputs and model contents.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

import numpy as np
import pandas as pd

from kiste import ROOT
from kiste_io import COMPARISONS, comparison, load_config, prepare
from tools.effect_design import CASES, DOSES, TARGETS, design, groups

CONFIG = ROOT / "config/novelli.yaml"
SIGNALS = dict(zip(COMPARISONS, ("OH", "HO2", "RO2", "kOH", "isoprene", "products", "CO")))


def summarize(frame, setup):
    if len(frame) != len(setup.forcing) or not np.isfinite(frame.values).all():
        raise ValueError("Incomplete or non-finite trajectory")
    measured = frame[frame.observed == 1]
    obs = setup.observations
    np.testing.assert_array_equal(measured.time_s, obs.time_s)
    out = {}
    for item in comparison("trial", frame, obs):
        tag = SIGNALS[item["metric"]]
        out["err_" + tag] = 100 * item["nmae"]
        out["ratio_" + tag] = item["ratio"]
        out["mean_" + tag] = item["model_mean"]
    # Also report OH with the interval used to set effective HONO left out.
    late = obs[obs.time_s >= setup.events.start_s.sort_values().iloc[1]]
    oh = next(x for x in comparison("trial", frame, late) if x["metric"] == "OH_cm3")
    out["err_OH_late"] = 100 * oh["nmae"]
    start = setup.events.start_s.min()
    window = frame[frame.time_s.between(start, obs.time_s.iloc[-1])]
    if not len(window) or window.time_s.iloc[0] != start:
        raise ValueError("Missing the first injection boundary")
    for site, case in zip(("C1", "C4"), CASES):
        fields = dict(k16=f"k16_{site}_s", Keq=f"Keq_{site}", Z=f"Z{site[1]}_cm3",
                      RO2=f"RO2_{site}_cm3", HPALD=f"HPALD{site[1]}_ppb", HPCE=f"HPCE{site[1]}_ppt")
        for name, col in fields.items():
            out[f"{name}_{case}"] = measured[col].mean()
        residual = frame[f"cum_F16_{site}_ppb"].copy()
        for field in ("F16", "F_HPALD", "F_DHP", "F_HPCE", "F_unassigned"):
            key = f"cum_{field}_{site}_ppb"
            counter = window[key]
            if (np.diff(counter) < -1.e-11).any():
                raise ValueError("Nonmonotone product integral")
            out[f"{field}_{case}"] = counter.iloc[-1] - counter.iloc[0]
            if field != "F16":
                residual -= frame[key]
        residual -= frame[f"ZZOH{site[1]}_cm3"] * 1.e9 / frame.air_cm3
        out[f"residual_{case}"] = residual.abs().max()
        if residual.abs().max() > 1.e-8:
            raise ValueError("The case-specific allyl budget does not close")
    for field in ("F16", "F_HPALD", "F_DHP", "F_HPCE", "F_unassigned"):
        out[field] = out[field+"_I"] + out[field+"_II"]
    if not np.isfinite(list(out.values())).all():
        raise ValueError("Invalid responses")
    return out


def simulate(models, setup, exe, jobs, cache):
    """Reuse only results from identical settings, EDF, binary, code and namelist."""
    with TemporaryDirectory() as tmp:
        base = Path(tmp)
        setup.write(base)
        files = {f.name: f.read_bytes() for f in base.iterdir()}
        h = sha256(exe.read_bytes())
        h.update(Path(__file__).read_bytes())
        h.update((ROOT/"kiste_io.py").read_bytes())
        h.update(setup.edf_sha256.encode())
        for name in sorted(files):
            h.update(files[name])
        cache = cache / h.hexdigest()
        cache.mkdir(parents=True, exist_ok=True)

        def one(name):
            body = models[name].encode()
            path = cache / (sha256(body).hexdigest()+".json")
            if path.exists():
                return json.loads(path.read_text())
            with TemporaryDirectory(dir=base) as run:
                folder = Path(run)
                for key, data in files.items():
                    (folder/key).write_bytes(data)
                (folder/"model.nml").write_bytes(body)
                proc = subprocess.run([exe, "model.nml", "experiment.nml"], cwd=folder,
                                      text=True, capture_output=True)
                if proc.returncode:
                    raise RuntimeError(f"{name} failed\n{proc.stdout}\n{proc.stderr}")
                row = summarize(pd.read_csv(folder/"timeseries.csv"), setup)
                partial = path.with_suffix(".tmp")
                partial.write_text(json.dumps(row, allow_nan=False))
                partial.replace(path)
                return row

        rows = []
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            for n, (name, row) in enumerate(zip(models, pool.map(one, models)), 1):
                rows.append(dict(model=name, **row))
                if n % 50 == 0 or n == len(models):
                    print(f"{n} / {len(models)} completed", flush=True)
    return pd.DataFrame(rows)


def refine(lookup):
    """Select paired checks at tighter tolerances for the small effects."""
    names = {"lim1", "m1", "m2", "m3", *TARGETS}
    for target in TARGETS:
        for ref in ("m3", "lim1"):
            all_on = frozenset(groups(ref))
            names.add(lookup[target, ref, frozenset()])
            for key in ("epoxide", "partition", "shift", "equilibrium"):
                names.add(lookup[target, ref, all_on-{key}])
            for site in CASES:
                names.add(lookup[target, ref, (all_on-{"epoxide"}) | {"epoxide_"+site}])
        names.add(lookup[target, "control", "other_shift"])
    return sorted(names)


def inputs(out, models, lookup):
    """Give the user every model and a readable map of all linked switches."""
    rows = []
    for (target, ref, active), name in lookup.items():
        switches = active if isinstance(active, str) else "+".join(sorted(active)) or "reference_capture"
        rows.append((target, ref, switches, name))
    index = pd.DataFrame(rows, columns=["target", "reference", "switches", "model"])
    index.to_csv(out/"models.csv", index=False)
    with ZipFile(out/"models.zip", "w") as z:
        for name, body in [("models.csv", index.to_csv(index=False)),
                           *((key+".nml", val) for key, val in models.items())]:
            entry = ZipInfo(name, date_time=(2026, 12, 17, 0, 0, 0))
            entry.external_attr = 0o100644 << 16
            z.writestr(entry, body, compress_type=ZIP_DEFLATED)


def run(out, exe, jobs, cache, edf=None):
    if jobs < 1:
        raise ValueError("jobs must be positive")
    out.mkdir(parents=True, exist_ok=True)
    models, lookup = design()
    inputs(out, models, lookup)
    frames = []
    for fine in (False, True):
        for dose in DOSES:
            chosen = {key: models[key] for key in refine(lookup)} if fine else models
            cfg = load_config(CONFIG)
            cfg["doses"] = dose
            if fine:
                cfg["chamber"].update(forcing_step_s=2., rtol=1.e-6, atol=.001)
            setup = prepare(cfg, CONFIG.parent, edf)
            print(f"{dose}, {len(chosen)} models, step = {setup.settings['forcing_step_s']} s", flush=True)
            df = simulate(chosen, setup, exe, jobs, cache)
            df.insert(0, "dose", dose)
            df.insert(0, "step_s", setup.settings["forcing_step_s"])
            frames.append(df)
    result = pd.concat(frames, ignore_index=True)
    result.to_csv(out/"runs.csv", index=False, float_format="%.14g")
    print(f"Verified the integrated product balance for {len(result)} trajectories.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT/"results/effects")
    parser.add_argument("--exe", type=Path, default=ROOT/"build/kiste")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--cache", type=Path, default=ROOT/"build/effects")
    parser.add_argument("--edf", type=Path)
    args = parser.parse_args()
    run(args.out, args.exe.resolve(), args.jobs, args.cache, args.edf)
