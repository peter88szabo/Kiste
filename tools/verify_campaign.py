"""Check the numerical consistency of the complete standard SAPHIR campaign."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd

from kiste import ROOT, saved_inputs
from kiste_io import COMPARISONS
from study_report import RUNS


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_scores(folder, model, series, obs, scores, split):
    """Independently recompute pointwise errors on the measurement grid."""
    window = series[series.observed == 1]
    np.testing.assert_array_equal(window.time_s, obs.time_s)
    for metric, source in COMPARISONS.items():
        valid = np.isfinite(obs[source].values)
        observed = obs[source].values[valid]
        simulated = window[metric].values[valid]
        row = scores.loc[(model, metric)]
        require(len(observed) == row.n == split.loc[(model, metric)], f"Sample count in {folder} {model} {metric}")
        np.testing.assert_allclose([row.ratio, row.nmae, row.rmse],
                                   [simulated.mean()/observed.mean(),
                                    np.abs(observed-simulated).sum()/np.abs(observed).sum(),
                                    np.sqrt(np.mean((observed-simulated)**2))], rtol=1.e-10)


def check_sensitivities(study):
    scores = pd.read_csv(study/"sensitivity_scores.csv")
    obs = pd.read_csv(study/"observations.csv")
    require(len(scores) == 115*7, "Missing scores for perturbations")
    original = pd.read_csv(study/"scores.csv").set_index(["model","metric"])
    for model, runs, comparisons in (("lim1",31,27), ("lim2_rcc",42,38), ("lim2",42,38)):
        folder = study/model
        tests = pd.read_csv(folder/"sensitivity.csv")
        traces = pd.read_csv(folder/"sensitivity_timeseries.csv")
        base = pd.read_csv(folder/"timeseries.csv").query("observed == 1")
        require(len(tests) == comparisons*93, f"Unexpected response count for {model}")
        require(len(traces) == runs*len(base), f"Missing trial times for {model}")
        require(np.isfinite(traces.select_dtypes("number")).all().all(), f"Nonfinite trial trace in {folder}")
        np.testing.assert_allclose(tests.baseline_mean, tests.metric.map(base.mean()), rtol=1.e-9, atol=1.e-18)
        center = tests.kind.isin(["rate_1pct", "branch_1pp"])
        expected = np.where(center, 50., 100.)*(tests.high_mean - tests.low_mean)/tests.baseline_mean.replace(0, np.nan)
        np.testing.assert_allclose(tests.response_pct, expected, rtol=1.e-8, atol=5.e-9, equal_nan=True)
        for (kind, param, value, side), trial in traces.groupby(["kind","parameter","trial_input","side"]):
            np.testing.assert_array_equal(trial.time_s.values, base.time_s.values)
            paired = scores[(scores.model == model) & (scores.kind == kind) &
                            (scores.parameter == param) & (scores.trial_input == value) &
                            (scores.side == side)].set_index("metric")
            for metric, source in COMPARISONS.items():
                valid = obs[source].notna().to_numpy()
                y, f = obs[source].to_numpy()[valid], trial[metric].to_numpy()[valid]
                row = paired.loc[metric]
                np.testing.assert_allclose([row.n, row.ratio, row.nmae],
                                           [len(y), f.sum()/y.sum(), abs(f-y).sum()/abs(y).sum()],
                                           rtol=1.e-10)
            tests_for_param = tests[(tests.kind==kind) & (tests.parameter==param)]
            field = "low" if side=="minus" else "high"
            matching = tests_for_param[tests_for_param[field+"_input"]==value].set_index("metric")
            cols = trial.columns[6:]
            np.testing.assert_allclose(trial[cols].mean(), matching.loc[cols,field+"_mean"], rtol=1.e-9, atol=1.e-18)
        part = scores[scores.model==model]
        values = original.loc[model].nmae
        np.testing.assert_allclose(part.delta_nmae_pp, 100*(part.nmae - part.metric.map(values)), atol=1.e-10)
    # Independent model-file run must reproduce the corresponding sensitivity contrast.
    alt = pd.read_csv(study/"lim2_fig3/timeseries.csv").query("observed == 1").mean()
    estimate = tests.query("kind == 'gamma5_figure_estimate'")
    np.testing.assert_allclose(estimate.high_mean, estimate.metric.map(alt), rtol=1.e-9, atol=1.e-18)


def check(root, paper=False):
    models, common, solvers = {}, {}, set()
    files, trajectories, maximum = 0, 0, 0.
    extra = ["peroxy_fates", "nominal_sensitivity", "nominal_controls"] if paper else []
    for name in [*RUNS, *extra]:
        folder = root/name
        manifest = json.loads((folder/"manifest.json").read_text())
        solvers.add(manifest["solver_sha256"])
        data = saved_inputs(folder)
        for rel in manifest["files"]:
            require((folder/rel).is_file() and (folder/rel).stat().st_size>0, f"Missing {folder/rel}")
            files += 1
        measured = not data.observations.empty
        if measured:
            scores = pd.read_csv(folder/"scores.csv").set_index(["model","metric"])
            split = pd.read_csv(folder/"injection_scores.csv").groupby(["model","metric"]).n.sum()
            expected_rows = {"day18":320, "day19":360}.get(name, 385)
            require(len(data.observations)==expected_rows, f"Observation count in {name}")
        for model, checksum in manifest["models"].items():
            trajectories += 1
            require(digest(folder/model/"model.nml")==checksum==models.setdefault(model,checksum),
                    f"Inconsistent model in {name}/{model}")
            path = folder/model/"timeseries.csv"
            if name in ("study","compare","assumptions","leuven"):
                require(digest(path)==common.setdefault(model,digest(path)), f"Different common trajectories for {model}")
            frame = pd.read_csv(path)
            require(np.isfinite(frame.values).all(), f"Nonfinite output in {path}")
            require((frame.drop(columns="OH_regeneration") >= -1.e-10).all().all(), f"Invalid sign in {path}")
            require((frame.filter(regex="^cum_").diff().iloc[1:]>=-1.e-11).all().all(), f"Decreasing integral in {path}")
            if measured:
                check_scores(folder, model, frame, data.observations, scores, split)
            for site, allyl in [("C1","ZZOH1_cm3"),("C4","ZZOH4_cm3")]:
                formed = frame[[f"cum_F_{k}_{site}_ppb" for k in ("HPALD","DHP","HPCE","unassigned")]].sum(axis=1)
                error = frame[f"cum_F16_{site}_ppb"] - formed - frame[allyl]*1.e9/frame.air_cm3
                maximum = max(maximum, abs(error).max())
                require(abs(error).max() < 1.e-8, f"Product closure in {path} {site}")
        print(f"{name}   {len(manifest['models'])} trajectories checked")
    require(len(solvers)==1 and len(models)==18, "Use a consistent standard campaign with all 18 mechanism files")
    check_sensitivities(root/"study")
    if paper:
        from tools.reaction_budget import verify as check_budgets
        check_budgets(root)
        nominal = root / "nominal_sensitivity"
        check_sensitivities(nominal)
        for model in ("lim1", "lim2", "lim2_rcc"):
            reference = root / "logged" / model / "timeseries.csv"
            require(digest(nominal/model/"timeseries.csv") == digest(reference),
                    f"Nominal baseline differs from the logged-dose run for {model}")
        require(digest(root/"nominal_controls"/"lim2"/"timeseries.csv") ==
                digest(root/"logged"/"lim2"/"timeseries.csv"),
                "Controls use a different nominal LIM2 baseline")
        fates = pd.read_csv(root/"reports"/"peroxy_fates.csv")
        require(len(fates) == 22 and (fates.groupby("model").species.sum() == 13).all(),
                "Expected both loss definitions for eleven mechanisms")
        require(fates.H16_quadrature_error_pct.abs().max() < 0.1, "Sampled 1,6-H flux differs from solver integral")
        exposure = pd.read_csv(root/"reports/isomer_exposure.csv")
        require(len(exposure) == 20 and not exposure.duplicated(["model", "case"]).any(),
                "Expected two isomer exposures for each reversible model")
        np.testing.assert_allclose(exposure.beta_ppb_s*exposure.K_beta_weighted*exposure.Z_over_Zeq*
                                   exposure.k16_Z_weighted_s, exposure.F16_grid_ppb, rtol=1.e-10)
        reference = fates[(fates.species==7) & (fates.model!="m0")].set_index("model").sort_index()
        observed = exposure.groupby("model").F16_grid_ppb.sum()
        np.testing.assert_array_equal(observed.index, reference.index)
        np.testing.assert_allclose(observed, reference.H16_ppb, rtol=1.e-10)
        channels = pd.read_csv(root/"reports/channel_budget.csv").set_index(["run", "model"])
        main = pd.read_csv(root/"reports/all_scores.csv")
        product = main[(main.metric=="PRODUCT_ppb") & main.run.isin(["study","logged","day18","day19"])]
        product = product.set_index(["run","model"])
        np.testing.assert_array_equal(channels.sort_index().index, product.sort_index().index)
        np.testing.assert_allclose(channels.GC_PRODUCT_ppb, product.loc[channels.index,"model_mean"])
        for field in ("F16", "F_HPCE"):
            totals = [channels[[f"{name}_{field}_C1", f"{name}_{field}_C4"]].sum(axis=1)
                      for name in ("grid","solver")]
            np.testing.assert_allclose(*totals, rtol=.001, atol=1.e-10)
    print(f"Checked {files} run files, {trajectories} baselines and {230 if paper else 115} perturbations.")
    print(f"Maximum absolute shift balance residual {maximum:.3g} ppbv.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT/"results")
    parser.add_argument("--paper", action="store_true", help="Also verify the additional paper runs")
    args = parser.parse_args()
    check(args.out, args.paper)
