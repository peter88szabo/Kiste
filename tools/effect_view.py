"""Build the offline comparison page entirely from checked-in model inputs and summaries."""
import argparse
from hashlib import sha256
from csv import DictReader
import json
from math import isclose
from pathlib import Path
from zipfile import ZipFile

from tools.case_i import LABELS, model as case_i_model
from tools.effect_design import DOSES, MODELS, REFERENCES, TARGETS, groups
from tools.run_effects import SIGNALS as MEASUREMENTS

ROOT = Path(__file__).resolve().parents[1]
TEMPLATE = Path(__file__).with_name("explorer.html")
OUTPUT = ROOT / "report/lim2-explorer.html"
# A signal has a descriptive label, the displayed unit and a multiplier.
SIGNALS = {
    "err_OH": ("OH", "%", 1),
    "err_HO2": ("HO₂*", "%", 1),
    "err_RO2": ("RO₂*", "%", 1),
    "err_kOH": ("OH reactivity", "%", 1),
    "err_isoprene": ("Isoprene", "%", 1),
    "err_products": ("GC sum", "%", 1),
    "err_CO": ("ΔCO", "%", 1),
    "err_OH_late": ("OH after first interval", "%", 1),
    "F16_I": ("Case I shifts", "ppbv", 1),
    "F16_II": ("Case II shifts", "ppbv", 1),
    "F16": ("All 1,6-H shifts", "ppbv", 1),
    "F_HPALD": ("HPALD formed", "ppbv", 1),
    "F_DHP": ("di-HPCARP formed", "ppbv", 1),
    "F_HPCE": ("HPCE formed", "pptv", 1000),
}


def payload(root):
    """Keep 10 s responses, switch identifiers and namelists. Omit raw chamber series."""
    def rows(name):
        with (root/name).open(encoding="utf-8", newline="") as stream:
            yield from DictReader(stream)

    def series(row, errors_only=False):
        return [float(row[k])*scale for k, (_, unit, scale) in SIGNALS.items()
                if not errors_only or unit == "%"]

    def require_match(a, b, name):
        if len(a) != len(b) or any(not isclose(x, y, rel_tol=2.e-9, abs_tol=1.e-11)
                                   for x, y in zip(a, b)):
            raise ValueError(f"Inconsistent {name}. Run make check-effects before building the page.")

    runs = {d: {} for d in DOSES}
    for r in rows("runs.csv"):
        if int(r["step_s"]) == 10:
            runs[r["dose"]][r["model"]] = series(r)
    index = {}
    for r in rows("models.csv"):
        key = r["target"]+"/"+r["reference"]
        index.setdefault(key, {})[r["switches"]] = r["model"]
    effects = {}
    for r in rows("effects.csv"):
        if r["component"] == "total":
            continue
        key = "/".join(r[k] for k in ("dose", "target", "reference"))
        row = effects.setdefault(key, {}).setdefault(r["component"], {})
        row[r["case"]+"_"+r["order"]] = series(r)
    grid = {}
    for r in rows("chamber_grid.csv"):
        if r["model"] in (*TARGETS, *REFERENCES):
            key = f'{float(r["hono_scale"]):g}/{float(r["inferred_fraction"]):g}'
            grid.setdefault(key, {})[r["model"]] = series(r, errors_only=True)
    for r in rows("previous_grid.csv"):
        key = f'{float(r["hono_scale"]):g}/{float(r["inferred_fraction"]):g}'
        model = r["model"]+"_previous"
        if r["model"] not in TARGETS or model in grid[key]:
            raise ValueError(f"Unexpected or duplicate earlier pair {model} at {key}")
        grid[key][model] = series(r, errors_only=True)
    grid_models = set(REFERENCES) | set(TARGETS) | {t+"_previous" for t in TARGETS}
    if len(grid) != 25 or any(set(entry) != grid_models for entry in grid.values()):
        raise ValueError("Missing chamber grid responses")
    names = set(runs[DOSES[0]])
    used = {model for lookup in index.values() for model in lookup.values()}
    if not used.issubset(names) or any(set(block) != names for block in runs.values()):
        raise ValueError("Missing or incomplete paired responses. Run make check-effects.")
    with ZipFile(root/"models.zip") as archive:
        if archive.read("models.csv") != (root/"models.csv").read_bytes():
            raise ValueError("The namelist archive and model index disagree")
        models = {n: archive.read(n+".nml").decode() for n in sorted(names)}
    for r in rows("m3_direct.csv"):
        model = r["model"]
        if model in ("m3_case2_ucc","m3_case2_rcc") and r["run"] in ("study","logged"):
            dose = "koh" if r["run"] == "study" else "logged"
            runs[dose][model] = series(r)
            models[model] = (MODELS/(model+".nml")).read_text(encoding="utf-8")
    seen = set()
    for r in rows("case_i.csv"):
        if r["run"] not in ("study", "logged"):
            continue
        dose = "koh" if r["run"] == "study" else "logged"
        target, setting = r["target"], r["setting"]
        name = f"{target}_{setting}"
        body = case_i_model(target, setting)
        if sha256(body.encode()).hexdigest() != r["sha256"] or (dose, name) in seen:
            raise ValueError(f"Stale or duplicate Case I control {name} for {dose}")
        seen.add((dose, name))
        runs[dose][name] = series(r)
        if setting == "eckart":
            require_match(runs[dose][name], runs[dose][target], f"{target} endpoint for {dose}")
        models[name] = body
    if len(seen) != len(DOSES)*len(TARGETS)*len(LABELS):
        raise ValueError("Missing Case I controls")
    for dose, key in [("koh", "1/1"), ("logged", "1/0")]:
        for name, response in grid[key].items():
            require_match(response, runs[dose][name][:len(response)], f"{name} grid endpoint for {dose}")
    distances = {}
    for filename in ("case_i_m3.csv", "case_i_windows.csv"):
        for r in rows(filename):
            if r["run"] not in ("study", "logged"):
                continue
            dose = "koh" if r["run"] == "study" else "logged"
            signal = "err_"+MEASUREMENTS[r["metric"]]
            key = "/".join([dose, r["target"], signal])
            block = distances.setdefault(key, [None]*4)
            segment = int(r.get("injection", 0))
            if block[segment] is not None:
                raise ValueError(f"Duplicate interval for {key}")
            block[segment] = [int(r["n"]), *(float(r[field]) for field in
                               ("m3_error_pct", "previous_error_pct", "eckart_error_pct",
                                "previous_to_m3_pct", "eckart_to_m3_pct", "update_over_m3_pct"))]
            if not segment:
                target = r["target"]
                metric = list(SIGNALS).index(signal)
                expected = [runs[dose][m][metric] for m in ("m3", target+"_previous", target)]
                require_match(block[0][1:4], expected, key+" daily errors")
    if len(distances) != len(DOSES)*len(TARGETS)*len(MEASUREMENTS) or any(
            None in segments for segments in distances.values()):
        raise ValueError("Incomplete Case I comparisons by injection")
    return dict(signals=SIGNALS, case_i=LABELS, distances=distances,
                groups={n: groups(n) for n in REFERENCES},
                runs=runs, models=models, index=index, effects=effects, grid=grid)


def render(root):
    data = json.dumps(payload(root), ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    # Keep namelist text in inert JSON even if a future comment includes HTML.
    template = TEMPLATE.read_text(encoding="utf-8")
    if template.count("@@KISTE_DATA@@") != 1:
        raise ValueError("Missing data marker in explorer template")
    return template.replace("@@KISTE_DATA@@", data.replace("<", "\\u003c"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT/"results/effects")
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    html = render(args.root)
    if args.check:
        if html != args.output.read_text(encoding="utf-8"):
            raise SystemExit("Stale LIM2 comparison page. Run make explorer.")
        print("Offline comparison agrees with the archived runs and models.")
    else:
        args.output.parent.mkdir(exist_ok=True, parents=True)
        args.output.write_text(html, encoding="utf-8")
        print(f"Wrote {args.output}")
