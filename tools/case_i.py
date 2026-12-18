"""Separate the Case I rate and equilibrium changes in both LIM2 variants.

Generate controls directly from the current presets. The two sheet entries
probe the disagreement in the February workbook. They are diagnostic values.
"""
import argparse
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from kiste import ROOT, integrate
from kiste_io import COMPARISONS, load_config, prepare
from tools.effect_design import CASE_I_EQ, CASE_I_RATE, MODELS, TARGETS
from tools.m3_diagnostic import SCHEDULES, read_profiles
from tools.peroxy_fates import exposure
from tools.run_effects import SIGNALS, simulate

OLD_EQ = "equilibrium='liu'"
# Labels denote what changes relative to the earlier Liu/Peeters inputs.
SETTINGS = {
    "previous": (.77, OLD_EQ),
    "rate_only": (CASE_I_RATE, OLD_EQ),
    "equilibrium_only": (.77, CASE_I_EQ),
    "eckart": (CASE_I_RATE, CASE_I_EQ),
    "sheet3": (CASE_I_RATE, CASE_I_EQ.replace("0.005", "0.004610602460793726")),
    "sheet4": (CASE_I_RATE, CASE_I_EQ.replace("0.005", "0.004018646190309413")),
    "constant_K": (CASE_I_RATE, CASE_I_EQ.replace("dh_over_r_k=1653", "dh_over_r_k=0")),
}
LABELS = {
    "previous": "Previous pair", "rate_only": "Eckart rate only",
    "equilibrium_only": "Reported K only", "eckart": "Both updates",
    "sheet3": "Sheet 3 K", "sheet4": "Sheet 4 K", "constant_K": "Constant K",
}
CONFIGS = {"study": "novelli", "logged": "novelli", "day18": "novelli_18", "day19": "novelli_19"}


def model(target, setting):
    """Keep Case II, exchange, product selectivity and photolysis fixed."""
    if target not in TARGETS:
        raise ValueError(f"Unknown LIM2 target {target}")
    body = (MODELS / f"{target}.nml").read_text()
    if setting == "eckart":
        return body
    start, case_ii = body.split("&case_ii\n")
    old = f"k16_298_s={CASE_I_RATE}, {CASE_I_EQ}"
    rate, eq = SETTINGS[setting]
    if start.count(old) != 1:
        raise ValueError("Check the Case I preset against the study inputs")
    start = start.replace(old, f"k16_298_s={rate}, {eq}")
    # Do not keep the default Case I provenance in a diagnostic file.
    header, first = start.split("&case_i\n")
    first = "\n".join(line for line in first.splitlines() if not line.lstrip().startswith("!"))
    return (header + "&case_i\n ! Case I control, " + LABELS[setting] + "\n" +
            first + "\n&case_ii\n" + case_ii)


def design():
    return {(target, setting): model(target, setting) for target in TARGETS for setting in SETTINGS}


def setup_for(schedule):
    path = ROOT / "config" / f"{CONFIGS[schedule]}.yaml"
    cfg = load_config(path)
    cfg["doses"] = SCHEDULES[schedule]
    return prepare(cfg, path.parent)


def simulate_all(root, exe, jobs, cache):
    if jobs < 1:
        raise ValueError("jobs must be positive")
    files = design()
    names = {f"{t}_{s}": (t, s) for t, s in files}
    models = {n: files[key] for n, key in names.items()}
    parts = []
    for schedule, dose in SCHEDULES.items():
        setup = setup_for(schedule)
        print(f"Case I on {schedule}, {dose} doses", flush=True)
        frame = simulate(models, setup, exe, jobs, cache)
        ids = frame.pop("model")
        frame.insert(0, "sha256", [sha256(models[n].encode()).hexdigest() for n in ids])
        frame.insert(0, "setting", [names[n][1] for n in ids])
        frame.insert(0, "target", [names[n][0] for n in ids])
        frame.insert(0, "run", schedule)
        parts.append(frame)
    out = root/"effects"
    out.mkdir(parents=True, exist_ok=True)
    pd.concat(parts, ignore_index=True).to_csv(out/"case_i.csv", index=False, float_format="%.14g")


def read(root):
    return pd.read_csv(root/"effects/case_i.csv").set_index(["run", "target", "setting"]).sort_index()


def distance_rows(obs, m3, previous, current):
    """Compare curves directly, using exactly the samples available for each signal."""
    frames = [x.loc[x.observed == 1] for x in (m3, previous, current)]
    for x in frames:
        np.testing.assert_array_equal(x.time_s, obs.time_s)
    for name, source in COMPARISONS.items():
        valid = np.isfinite(obs[source].to_numpy())
        y = obs[source].to_numpy()[valid]
        ref, a, b = [x[name].to_numpy()[valid] for x in frames]

        def relative(x, baseline):
            scale = np.abs(baseline).sum()
            if scale <= 0. or not np.isfinite(scale):
                raise ValueError(f"No nonzero reference for {name}")
            return 100 * np.abs(x-baseline).sum() / scale

        yield dict(metric=name, n=len(y), m3_error_pct=relative(ref,y),
                   previous_error_pct=relative(a,y), eckart_error_pct=relative(b,y),
                   previous_to_m3_pct=relative(a,ref), eckart_to_m3_pct=relative(b,ref),
                   update_over_m3_pct=100*np.abs(b-a).sum()/np.abs(ref).sum())


def windows(setup, m3, previous, current):
    """Split at logged feed starts. Include the last sample, allow chemical carryover."""
    starts = sorted(set(setup.events.loc[setup.events.species == "C5H8", "start_s"]))
    obs = setup.observations
    for i, t0 in enumerate(starts):
        last = i == len(starts)-1
        t1 = obs.time_s.iloc[-1] if last else starts[i+1]

        def portion(frame):
            return frame[frame.time_s.between(t0, t1, inclusive="both" if last else "left")]

        measured, ref, a, b = map(portion, (obs, m3, previous, current))
        ref = ref[ref.observed == 1]
        for row in distance_rows(measured, ref, a, b):
            key = row["metric"]
            y = measured[COMPARISONS[key]].to_numpy()
            valid = np.isfinite(y)
            yield dict(injection=i+1, start_s=t0, end_s=t1, **row,
                       delta_nmae_pp=row["eckart_error_pct"]-row["previous_error_pct"],
                       obs_abs_sum=np.abs(y[valid]).sum(),
                       m3_abs_sum=np.abs(ref[key].to_numpy()[valid]).sum())


PRODUCTS = ["MVK_ppb", "MACR_ppb", "ISOPOOH_ppb"]


def gc_means(obs, series):
    """Keep the original GC sampling mask when separating the three model components."""
    measured = series.loc[series.observed == 1]
    np.testing.assert_array_equal(measured.time_s, obs.time_s)
    observed = obs[COMPARISONS["PRODUCT_ppb"]].to_numpy()
    valid = np.isfinite(observed)
    x = measured.loc[valid, [*PRODUCTS, "PRODUCT_ppb"]]
    if x.empty or not np.isfinite(x.to_numpy()).all():
        raise ValueError("Missing predicted or measured GC signal")
    np.testing.assert_allclose(x[PRODUCTS].sum(axis=1), x.PRODUCT_ppb, rtol=2.e-10)
    return dict(n=len(x), observed_mean_ppb=observed[valid].mean(), **x.mean().to_dict())


def compare_profiles(root, exe):
    """Replay the earlier pair for direct distances from M3 and overlaid time series."""
    from plotting.chamber import STYLE, SIGNALS as PANELS, mpl, PdfPages, time_panels
    meta = {"CreationDate": None, "ModDate": None, "Title": "Case I kinetics in the SAPHIR chamber"}
    out = root/"reports"
    out.mkdir(parents=True, exist_ok=True)
    records, intervals, previous, products = [], [], [], []
    with mpl.rc_context(STYLE), PdfPages(out/"case_i_chamber.pdf", metadata=meta) as book:
        for schedule in SCHEDULES:
            profiles = root / "m3_case" / schedule
            saved, series = read_profiles(profiles)
            setup = setup_for(schedule)
            if setup.edf_sha256 != saved.edf_sha256:
                raise ValueError(f"Different observation file for {schedule}")
            for target in TARGETS:
                old = target+"_previous"
                with TemporaryDirectory() as work:
                    path = Path(work)/f"{old}.nml"
                    path.write_text(model(target, "previous"))
                    scratch = Path(work)/"run"
                    baseline = Path(work)/"baseline"
                    setup.write(baseline)
                    for file in ("forcing.dat", "events.dat", "experiment.nml"):
                        if (baseline/file).read_bytes() != (profiles/"m3"/file).read_bytes():
                            raise ValueError(f"Different {file} for {schedule}")
                    # Request both beta concentrations on the same measurement
                    # grid used by the independent primary peroxy budget.
                    replay = setup
                    if schedule == "study":
                        species = [*setup.species, "ISOPBO2", "ISOPDO2"]
                        replay = replace(setup, species=list(dict.fromkeys(species)))
                    series[old] = integrate(path, replay, scratch, exe, False)
                    if schedule == "study":
                        previous.extend(exposure(series[old].query("observed == 1"), target))
                curves = (series["m3"], series[old], series[target])
                for setting, curve in zip(["previous", "eckart"], curves[1:]):
                    products.append(dict(run=schedule, target=target, setting=setting,
                                         **gc_means(setup.observations, curve)))
                for row in distance_rows(setup.observations, *curves):
                    records.append(dict(run=schedule, target=target, **row))
                for row in windows(setup, *curves):
                    intervals.append(dict(run=schedule, target=target, **row))
                if schedule in ("study", "logged"):
                    dose = "Inferred" if schedule == "study" else "Logged"
                    method = target[-3:].upper()
                    name = f"case_i_{method.lower()}_{schedule}"
                    time_panels(out/name, f"Case I kinetics in LIM2-{method} and M3",
                                f"SAPHIR    ·    20 July 2016    ·    {dose} feeds    ·    Earlier and updated pairs change only the Case I shift and Z/β equilibrium.",
                                PANELS, ["m3", target, old], setup, series, book=book)
    pd.DataFrame(records).to_csv(root/"effects/case_i_m3.csv", index=False, float_format="%.14g")
    pd.DataFrame(intervals).to_csv(root/"effects/case_i_windows.csv", index=False, float_format="%.14g")
    pd.DataFrame(previous).to_csv(root/"effects/previous_exposure.csv", index=False, float_format="%.13g")
    pd.DataFrame(products).to_csv(root/"effects/case_i_products.csv", index=False, float_format="%.14g")


def check_exposure(root, data):
    """Reconstruct both sampled shift integrals from their four factors."""
    earlier = pd.read_csv(root/"effects/previous_exposure.csv").set_index(["model", "case"]).sort_index()
    expected = pd.MultiIndex.from_product([TARGETS, ["I", "II"]], names=earlier.index.names)
    pd.testing.assert_index_equal(earlier.index, expected.sort_values())
    if not np.isfinite(earlier.values).all() or (earlier.values <= 0.).any():
        raise ValueError("Check exposure of earlier Case I controls")
    np.testing.assert_array_equal(earlier[["start_s", "end_s"]], np.tile([30930, 53970], (4,1)))
    np.testing.assert_allclose(earlier.beta_ppb_s * earlier.K_beta_weighted, earlier.Zeq_ppb_s)
    np.testing.assert_allclose(earlier.Zeq_ppb_s * earlier.Z_over_Zeq, earlier.Z_ppb_s)
    np.testing.assert_allclose(earlier.Z_ppb_s * earlier.k16_Z_weighted_s, earlier.F16_grid_ppb)
    for (model, case), entry in earlier.iterrows():
        # The solver also integrates the first 210 s before the measurement grid.
        full = data.at[("study", model, "previous"), "F16_"+case]
        np.testing.assert_allclose(entry.F16_grid_ppb, full, rtol=.02)
    return earlier


def check_distances(root, data, direct):
    table = pd.read_csv(root/"effects/case_i_m3.csv").set_index(["run", "target", "metric"]).sort_index()
    index = pd.MultiIndex.from_product([list(SCHEDULES), TARGETS, list(SIGNALS)], names=table.index.names)
    pd.testing.assert_index_equal(table.index, index.sort_values())
    if not np.isfinite(table.values).all() or (table.values < 0.).any() or (table.n < 1).any():
        raise ValueError("Check direct comparisons to M3")
    sub = pd.read_csv(root/"effects/case_i_windows.csv").set_index(
        ["run", "target", "metric", "injection"]).sort_index()
    expected = pd.MultiIndex.from_product(
        [list(SCHEDULES), TARGETS, list(SIGNALS), (1, 2, 3)], names=sub.index.names)
    pd.testing.assert_index_equal(sub.index, expected.sort_values())
    if not np.isfinite(sub.values).all() or (sub.drop(columns="delta_nmae_pp").values < 0.).any():
        raise ValueError("Check Case I injection profiles")
    np.testing.assert_allclose(sub.delta_nmae_pp, sub.eckart_error_pct-sub.previous_error_pct, atol=1e-10)
    windows = pd.read_csv(root/"effects/m3_windows.csv").set_index(
        ["run", "model", "metric", "injection"]).sort_index()
    for (run, target, key), row in table.iterrows():
        interval = sub.loc[run, target, key]
        ref = windows.loc[run, "m3", key]
        np.testing.assert_array_equal(interval[["n", "start_s", "end_s"]], ref[["n", "start_s", "end_s"]])
        np.testing.assert_allclose(interval.m3_error_pct, 100*ref.nmae, rtol=2e-9)
        np.testing.assert_allclose(interval.eckart_error_pct, 100*windows.loc[run, target, key].nmae, rtol=2e-9)
        np.testing.assert_allclose(interval.obs_abs_sum, ref.n*ref.mae/ref.nmae, rtol=2e-9)
        # All 20 July samples are after the first feed. Day 18 starts earlier.
        if run in ("study", "logged"):
            if row.n != interval.n.sum():
                raise ValueError(f"Different sample count for {run}, {key}")
            for column in table.columns.drop("n"):
                scale = interval.obs_abs_sum if column.endswith("_error_pct") else interval.m3_abs_sum
                np.testing.assert_allclose(np.average(interval[column], weights=scale), row[column], rtol=2e-9)
            if key == "OH_cm3":
                late = interval.loc[2:]
                np.testing.assert_allclose(np.average(late.previous_error_pct, weights=late.obs_abs_sum),
                                           data.at[(run, target, "previous"), "err_OH_late"], rtol=2e-9)
        signal = "err_"+SIGNALS[key]
        np.testing.assert_allclose([row.m3_error_pct, row.previous_error_pct, row.eckart_error_pct],
                                   [direct.loc[(run,"m3"), signal], data.loc[(run,target,"previous"), signal],
                                    data.loc[(run,target,"eckart"), signal]], rtol=2.e-9)
        a, b, d = row.previous_to_m3_pct, row.eckart_to_m3_pct, row.update_over_m3_pct
        if abs(a-b) > d+1e-10 or a+b < d-1e-10:
            raise ValueError("Inconsistent distances for the three model curves")
    print(f"Checked {len(table)} model distances and {len(sub)} Case I interval comparisons.")

    products = pd.read_csv(root/"effects/case_i_products.csv").set_index(data.index.names).sort_index()
    subset = data[data.index.get_level_values("setting").isin(["previous", "eckart"])]
    pd.testing.assert_index_equal(products.index, subset.index)
    if not np.isfinite(products.values).all():
        raise ValueError("Non-finite GC components")
    np.testing.assert_allclose(products[PRODUCTS].sum(axis=1), subset.mean_products, rtol=2.e-10)
    np.testing.assert_allclose(products.PRODUCT_ppb, subset.mean_products, rtol=2.e-10)
    np.testing.assert_allclose(products.observed_mean_ppb * subset.ratio_products,
                               subset.mean_products, rtol=2.e-10)
    for (run, target, _), n in products.n.items():
        if n != table.at[(run, target, "PRODUCT_ppb"), "n"]:
            raise ValueError("Unequal GC sample counts")


def verify(root):
    """Check all four combinations, the two K estimates and the temperature control."""
    data = read(root)
    expected = pd.MultiIndex.from_product([list(SCHEDULES), TARGETS, list(SETTINGS)], names=data.index.names)
    pd.testing.assert_index_equal(data.index, expected.sort_values())
    files = design()
    numeric = data.drop(columns="sha256")
    if not np.isfinite(numeric.values).all() or numeric.filter(regex="^residual_").max().max() >= 1.e-8:
        raise ValueError("Nonfinite Case I response or unclosed allyl budget")
    direct = pd.read_csv(root/"effects/m3_direct.csv").set_index(["run","model"]).sort_index()
    check_distances(root, data, direct)
    check_exposure(root, data)
    for (run, target, setting), row in data.iterrows():
        if row.sha256 != sha256(files[target, setting].encode()).hexdigest():
            raise ValueError(f"Stale {target} control for {setting}")
        ref = direct.loc[run, target]
        if setting == "eckart":
            np.testing.assert_allclose(row[ref.index].astype(float), ref, rtol=2.e-10, atol=1.e-12)
        rate, _ = SETTINGS[setting]
        factor = {"previous": 2.14*np.exp(-1653/298), "rate_only": 2.14*np.exp(-1653/298),
                  "sheet3": .004610602460793726, "sheet4": .004018646190309413}.get(setting, .005)
        ratio = .005 if setting == "constant_K" else ref.Keq_I*factor/.005
        np.testing.assert_allclose([row.k16_I, row.Keq_I, row.k16_II, row.Keq_II],
                                   [ref.k16_I*rate/CASE_I_RATE, ratio, ref.k16_II, ref.Keq_II],
                                   rtol=2.e-10)
        for site in ("I", "II"):
            for product in ("F_HPALD", "F_DHP", "F_HPCE"):
                np.testing.assert_allclose(row[product+"_"+site]/row["F16_"+site],
                                           ref[product+"_"+site]/ref["F16_"+site], rtol=1.e-8)
    print(f"Verified the kinetics, products and updated endpoints of {len(data)} Case I comparisons.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT/"results")
    parser.add_argument("--exe", type=Path, default=ROOT/"build/kiste")
    parser.add_argument("--cache", type=Path, default=ROOT/"build/effects")
    parser.add_argument("--jobs", type=int, default=2)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--check", action="store_true", help="Check saved comparisons without integrating")
    action.add_argument("--export", type=Path, help="Write the 14 standalone inputs without integrating")
    args = parser.parse_args()
    if args.export:
        args.export.mkdir(parents=True, exist_ok=True)
        for (target, setting), text in design().items():
            (args.export/f"{target}_{setting}.nml").write_text(text)
    else:
        if not args.check:
            simulate_all(args.out, args.exe.resolve(), args.jobs, args.cache)
            compare_profiles(args.out, args.exe.resolve())
        verify(args.out)
