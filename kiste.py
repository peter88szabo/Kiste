#!/usr/bin/env python3
"""Compare standalone model namelists under identical box conditions."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd
import yaml

from kiste_io import Inputs, comparison, load_config, prepare, sensitivity_scores
from kiste_report import write_report

ROOT = Path(__file__).resolve().parent


def mechanism(value):
    """Select a bundled model by name or any user-supplied .nml path."""
    path = Path(value)
    if not path.is_file():
        filename = path if path.suffix == ".nml" else path.with_name(path.name + ".nml")
        path = ROOT / "models" / filename
    if not path.is_file() or path.suffix != ".nml" or not re.fullmatch(r"[a-zA-Z0-9][\w.-]*", path.stem):
        raise ValueError(f"Unknown model {value!r}. Use --list-models or provide a .nml file.")
    # Keep the requested output key even for an alias such as lim2.nml.
    return path.absolute()


def integrate(path, setup, folder, executable, study):
    folder.mkdir(parents=True, exist_ok=True)
    setup.write(folder, study)
    shutil.copyfile(path, folder / "model.nml")
    result = subprocess.run([executable, "model.nml", "experiment.nml"], cwd=folder,
                            capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(f"{path.name} failed\n{result.stdout}\n{result.stderr}")
    (folder / "solver.log").write_text(result.stdout + result.stderr)
    print(result.stdout.strip(), flush=True)
    series = pd.read_csv(folder / "timeseries.csv")
    if not np.isfinite(series.to_numpy()).all() or len(series) != len(setup.forcing):
        raise RuntimeError(f"Missing or non-finite output for {path.name}")
    return series


def summarize(series):
    rows = []
    for model, frame in series.items():
        window = frame[frame.observed == 1]
        entry = {"model": model, "n_times": len(window)}
        for name in ["k16_C1_s", "k16_C4_s", "kbulk_s", "kbulk_C1_s", "kbulk_C4_s",
                     "kbulk_ss_s", "kbulk_ss_298_s", "fZ_ss_C1", "fZ_ss_C4",
                     "HPALD1_ppb", "HPALD4_ppb", "HPCE1_ppt", "HPCE4_ppt", "OH_cm3", "HO2star_cm3",
                     "RO2star_cm3", "kOH_s", "ISOP_ppb", "PRODUCT_ppb", "CO_delta_ppb"]:
            entry["mean_" + name] = window[name].mean()
        for name in ["HPCE1_ppt", "HPCE4_ppt", "HPALD1_ppb", "HPALD4_ppb"]:
            entry["peak_" + name] = window[name].max()
        # Pooled flux divided by the summed primary pool. This differs
        # from a mean of the instantaneous bulk rate in a varying chamber.
        den = window[["RO2_C1_cm3", "RO2_C4_cm3"]].to_numpy().sum()
        num = window[["F16_C1", "F16_C4"]].to_numpy().sum()
        entry["pool_weighted_kbulk_s"] = num / den if den else np.nan
        rows.append(entry)
    return pd.DataFrame(rows)


def interval_diagnostics(setup, series):
    """Compare successive injection windows, allowing carryover between them."""
    starts = sorted(set(setup.events.loc[setup.events.species == "C5H8", "start_s"]))
    last = setup.forcing.loc[setup.forcing.observed == 1, "time_s"].max()
    starts = [s for s in starts if s < last]
    paired, formation = [], []
    for i, t0 in enumerate(starts):
        final = i == len(starts) - 1
        t1 = last if final else starts[i+1]
        obs = setup.observations
        if not obs.empty:
            obs = obs[obs.time_s.between(t0, t1, inclusive="both" if final else "left")]
        for model, frame in series.items():
            window = dict(injection=i+1, start_s=t0, end_s=t1)
            for row in comparison(model, frame, obs):
                paired.append({**window, **row})
            selected = frame[frame.time_s.between(t0, t1)]
            # The solver accumulates gross production at its internal
            # stages. Differencing the recorded integrals also works for
            # feeds faster than the reporting step.
            totals = {}
            for site in ("C1", "C4"):
                for flux in ("F16", "F_HPALD", "F_DHP", "F_HPCE", "F_unassigned"):
                    field = f"{flux}_{site}_ppb"
                    counter = selected["cum_" + field]
                    totals[field] = counter.iloc[-1] - counter.iloc[0]
            converted = sum(v for k, v in totals.items() if not k.startswith("F16_"))
            epoxide = totals["F_HPCE_C1_ppb"] + totals["F_HPCE_C4_ppb"]
            formation.append(dict(model=model, **window, **totals,
                                  HPCE_fraction_of_products=epoxide/converted if converted else np.nan))
    return pd.DataFrame(paired), pd.DataFrame(formation)


def analyze(out, setup, series, study_names, plots=True, study_source=None):
    scores = pd.DataFrame([row for model, frame in series.items()
                           for row in comparison(model, frame, setup.observations)])
    if not scores.empty:
        scores.to_csv(out / "scores.csv", index=False)
        fitted = []
        for name in study_names:
            source = (study_source or out) / name / "sensitivity_timeseries.csv"
            if source.is_file():
                fitted.extend(sensitivity_scores(name, pd.read_csv(source), scores, setup.observations))
        if fitted:
            pd.DataFrame(fitted).to_csv(out / "sensitivity_scores.csv", index=False)
    segments, formation = interval_diagnostics(setup, series)
    if not segments.empty:
        segments.to_csv(out / "injection_scores.csv", index=False)
    if not formation.empty:
        formation.to_csv(out / "formation.csv", index=False)
    summary = summarize(series)
    summary.to_csv(out / "summary.csv", index=False)
    if plots:
        from plotting.chamber import plot_run
        plot_run(out, setup, series, scores, study_names, study_source)
    write_report(out, series, setup, scores, summary, study_names, study_source)


def publish(folder, out):
    """Replace only the files produced by this successful run."""
    for file in sorted(folder.rglob("*")):
        if file.is_file():
            dest = out / file.relative_to(folder)
            dest.parent.mkdir(parents=True, exist_ok=True)
            file.replace(dest)


def saved_inputs(out):
    """Load the archived forcing, injections and observations from a completed run."""
    manifest = json.loads((out / "manifest.json").read_text())
    cfg = load_config(out / "settings.yaml")
    obs = pd.read_csv(out / "observations.csv") if manifest["edf_sha256"] else pd.DataFrame()
    return Inputs(pd.read_csv(out / "forcing.csv"), obs, pd.read_csv(out / "injections.csv"),
                  cfg["chamber"], cfg["species"], manifest["edf_sha256"])


def replot(out):
    """Redraw saved runs without compiling or re-reading an external EDF."""
    manifest = json.loads((out / "manifest.json").read_text())
    setup = saved_inputs(out)
    series = {model: pd.read_csv(out / model / "timeseries.csv") for model in manifest["models"]}
    # A previous experiment may have used this same directory. Generate
    # the current report in isolation so unrelated figures stay unlisted.
    with tempfile.TemporaryDirectory(dir=out, prefix=".kiste-") as tmp:
        folder = Path(tmp)
        analyze(folder, setup, series, manifest["studies"], study_source=out)
        files = {f for f in manifest["files"] if not f.startswith("plots/")}
        files.update(str(f.relative_to(folder)) for f in folder.rglob("*") if f.is_file())
        manifest["files"] = sorted(files)
        (folder / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        publish(folder, out)


def run(args, out):
    cfg = load_config(args.config)
    if args.species:
        cfg["species"] = args.species
    if args.doses:
        cfg["doses"] = args.doses
    if args.duration is not None:
        for event in cfg.get("events", []):
            if event["species"] == "C5H8":
                event["duration_s"] = args.duration
    if args.forcing_step is not None:
        cfg.setdefault("chamber", {})["forcing_step_s"] = args.forcing_step
    if args.hono_scale is not None:
        if not np.isfinite(args.hono_scale) or args.hono_scale < 0:
            raise ValueError("--hono-scale must be a finite nonnegative multiplier")
        chamber = cfg.setdefault("chamber", {})
        chamber["hono_cm3"] = float(chamber.get("hono_cm3", 0))*args.hono_scale
    paths = [mechanism(s) for s in (args.models or cfg["models"])]
    studies = [mechanism(s) for s in args.study]
    paths.extend(s for s in studies if s not in paths)
    if not paths or len({p.stem for p in paths}) != len(paths):
        raise ValueError("Supply at least one model and use distinct model filenames")
    setup = prepare(cfg, args.config.resolve().parent, args.edf)
    if args.jobs < 1:
        raise ValueError("--jobs must be positive")
    exe = args.exe.resolve()
    if not exe.is_file():
        raise ValueError(f"Missing executable {exe}. Run make first.")
    study_names = [p.stem for p in studies]
    cfg["models"] = [p.stem for p in paths]
    cfg["chamber"] = setup.settings
    cfg["species"] = setup.species
    if "edf" in cfg:
        source = args.edf or (args.config.resolve().parent / cfg["edf"])
        cfg["edf"] = os.path.relpath(source, args.out)
    (out / "settings.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
    setup.forcing.to_csv(out / "forcing.csv", index=False)
    setup.events.to_csv(out / "injections.csv", index=False)
    if not setup.observations.empty:
        setup.observations.to_csv(out / "observations.csv", index=False)
    # KPP has global state, so each mechanism runs in a separate process.
    def solve(path):
        return integrate(path, setup, out / path.stem, exe, path in studies)

    with ThreadPoolExecutor(max_workers=args.jobs) as executor:
        series = dict(zip([p.stem for p in paths], executor.map(solve, paths)))
    analyze(out, setup, series, study_names, not args.no_plots)
    # The manifest also identifies exactly which files belong to this run
    # when the user has retained other results in the same directory.
    manifest = dict(edf_sha256=setup.edf_sha256, solver_sha256=sha256(exe.read_bytes()).hexdigest(),
                    models={p.stem: sha256((out / p.stem / "model.nml").read_bytes()).hexdigest() for p in paths},
                    studies=study_names,
                    files=sorted(str(p.relative_to(out)) for p in out.rglob("*") if p.is_file()))
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT / "config/novelli.yaml")
    parser.add_argument("--exe", type=Path, default=ROOT / "build/kiste")
    parser.add_argument("--out", type=Path, default=ROOT / "results")
    parser.add_argument("--replot", type=Path, help="Rebuild plots and scores from an existing result directory")
    parser.add_argument("--edf", type=Path, help="Override the SAPHIR EDF path")
    parser.add_argument("--models", nargs="+", help="Model names or .nml paths in plotting order")
    parser.add_argument("--study", nargs="+", default=[], help="Also run sensitivities for these models")
    parser.add_argument("--list-models", action="store_true")
    parser.add_argument("--doses", choices=["koh", "logged", "tier2"])
    parser.add_argument("--duration", type=float, help="C5H8 feed duration (s), zero for a pulse")
    parser.add_argument("--forcing-step", type=float, help="Maximum environmental update interval (s)")
    parser.add_argument("--hono-scale", type=float, help="Multiply the configured effective HONO concentration")
    parser.add_argument("--species", nargs="+", help="Extra MCM names, or all")
    parser.add_argument("--no-plots", action="store_true")
    parser.add_argument("--jobs", type=int, default=1, help="Number of simultaneous model processes")
    args = parser.parse_args()
    if args.replot:
        replot(args.replot)
        print("Updated", args.replot / "report.md")
        return
    if args.list_models:
        for path in sorted((ROOT / "models").glob("*.nml")):
            print(f"{path.stem:20} {path.read_text().splitlines()[0].lstrip('! ')}")
        return
    if args.doses == "tier2" and args.duration is not None:
        parser.error("Tier-2 doses use instantaneous pulses. Omit --duration.")
    args.out.mkdir(parents=True, exist_ok=True)
    # Publish only complete runs. Preserve unrelated user files.
    with tempfile.TemporaryDirectory(dir=args.out, prefix=".kiste-") as tmp:
        folder = Path(tmp)
        run(args, folder)
        publish(folder, args.out)
    print("Results written to", args.out / "report.md")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, RuntimeError, FileNotFoundError, yaml.YAMLError) as exc:
        sys.exit(f"Kiste error — {exc}")
