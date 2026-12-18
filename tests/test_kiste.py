from io import StringIO
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from kiste import ROOT, integrate, interval_diagnostics, mechanism, replot
from kiste_io import COMPARISONS, comparison, load_config, prepare, sensitivity_scores


BIN = Path(os.environ.get("KISTE_EXE", ROOT / "build/kiste")).resolve()
LOW_NO = ROOT / "config/novelli.yaml"


def empty_chamber():
    return dict(models=["lim2"], species=["HPCE1"], start_s=0., end_s=600., output_step_s=100.,
                constant=dict(T=298, P=1013.25, H2O=0, DILUTION=0, M_NO=0, M_NO2=0, M_O3=0, SZA=100),
                chamber=dict(rtol=1.e-8, atol=.001, forcing_step_s=33.), events=[])


def add(cfg, species, start, duration, amount):
    cfg["events"].append(dict(species=species, start_s=start, duration_s=duration, amount_ppb=amount))


class Chemistry(unittest.TestCase):
    def test_all_york_fluxes_and_derivatives(self):
        def read(exe):
            body = subprocess.check_output(BIN.with_name(exe), text=True, cwd=ROOT)
            return {(i, k): float(y) for i, k, y in (r.split(",") for r in body.splitlines())}

        original, extended = read("reference"), read("current")
        self.assertEqual(len(original), 3 * (1944 + 610))
        self.assertEqual(len(extended), 3 * (1944 + 627))
        np.testing.assert_allclose([extended[k] for k in original], list(original.values()),
                                   rtol=2.e-12, atol=1.e-28)

    def test_all_presets(self):
        names = set(subprocess.check_output([BIN, "--list-species"], text=True).splitlines())
        self.assertEqual(len(names), 616)
        self.assertTrue({"C5H8", "C5HPALD1", "C5HPALD2", "HPCE1", "HPCE4", "OH", "HO2"} <= names)
        self.assertTrue({"RO2POOL", "YBG"}.isdisjoint(names))
        for path in (ROOT / "models").glob("*.nml"):
            with self.subTest(model=path.stem):
                rates = pd.read_csv(StringIO(subprocess.check_output([BIN, path], text=True)))
                self.assertEqual(len(rates), 16)
                self.assertEqual(set(rates.site), {"C1", "C4"})
                self.assertTrue(np.all(rates.drop(columns=["site"]).to_numpy() >= 0))
                yields = rates.filter(regex="_yield$").sum(axis=1)
                # Disabling one arm's shift still permits capture of an
                # externally injected post-shift allyl in a resolved file.
                active = (rates.k16_s > 0) | (rates.k_capture_cm3_s > 0)
                np.testing.assert_allclose(yields, active.astype(float), atol=1.e-9)
                if path.stem == "lim2":
                    r = rates[rates.T_K == 300]
                    np.testing.assert_allclose(r.HPCE_yield, [.00003, .0125])
                    np.testing.assert_allclose(r.HPALD_yield, [.85, .5])
                    np.testing.assert_allclose(r.diHPCARP_yield, [.14997, .4875])

    def test_invalid_branches(self):
        valid = mechanism("lim2").read_text()
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "invalid.nml"
            for old, new in [("alpha=0.85", "alpha=0.80"), ("hpce_from_gamma=0.025", "hpce_from_gamma=1.025"),
                             ("shift='lim1'", "shift='rcc'"), ("k16_298_s=9.37", "k16_298_s=-2.0"),
                             ("hpce_loss_s=0.0", "hpce_loss_s=-0.1"), ("capture_cm3_s=1.3e-11", "capture_cm3_s=0"),
                             ("keq_298=0.005", "keq_298=0"), ("keq_298=0.005", "keq_298=-0.005"),
                             ("keq_298=0.005, ", ""), (", dh_over_r_k=1653", ""),
                             ("equilibrium='vanthoff'", "equilibrium='liu'"),
                             ("dh_over_r_k=1653", "dh_over_r_k=NaN"),
                             ("gamma=0.15", "gamma=-1.0"), ("gamma=0.15", "gamma=0.15, hpce_cm3_s=0.1"),
                             ("hpce_from_gamma=0.025", "hpce_cm3_s=1.3e-11")]:
                with self.subTest(change=new):
                    self.assertIn(old, valid)
                    path.write_text(valid.replace(old, new))
                    result = subprocess.run([BIN, path], capture_output=True, text=True)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn("ERROR STOP", result.stderr)

    def test_equivalent_partial_rates(self):
        baseline = mechanism("lim2")
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "rates.nml"
            body = baseline.read_text()
            body = body.replace("hpald_from_alpha=1.0", "hpald_alpha_cm3_s=2.04e-11", 1)
            body = body.replace("hpald_from_alpha=1.0", "hpald_alpha_cm3_s=6.5e-12", 1)
            body = body.replace("hpce_from_gamma=0.0002", "hpce_cm3_s=7.2e-16")
            body = body.replace("hpce_from_gamma=0.025", "hpce_cm3_s=1.625e-13")
            path.write_text(body)
            def reference(file):
                return pd.read_csv(StringIO(subprocess.check_output([BIN, file], text=True)))
            pd.testing.assert_frame_equal(reference(path), reference(baseline), rtol=1.e-12, atol=1.e-15)
            p = ROOT / "config/example.yaml"
            setup = prepare(load_config(p), p.parent)
            expected = integrate(baseline, setup, Path(d)/"base", BIN, False)
            actual = integrate(path, setup, Path(d)/"test", BIN, False)
            np.testing.assert_allclose(actual, expected, rtol=5.e-8, atol=1.e-11)

    def test_independent_case_override(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "custom.nml"
            path.write_text(mechanism("lim2").read_text().replace("alpha=0.85, gamma=0.15", "alpha=0.8")
                            .replace("shift='lim1', k16_298_s=1.198045", "shift='constant', k16_298_s=0.4"))
            rates = pd.read_csv(StringIO(subprocess.check_output([BIN, path], text=True)))
            np.testing.assert_allclose(rates[rates.site == "C1"].k16_s, .4)
            np.testing.assert_allclose(rates[rates.site == "C1"].HPCE_yield, .2*.0002)
            weight = (1/300 - 1/298) / (1/305 - 1/298)
            k300 = 9.37**(1-weight)*14.02**weight
            np.testing.assert_allclose(rates[rates.site == "C4"].k16_s,
                                       [3.14, 5.82, 7.85, 9.37, k300, 14.02, 18.68, 32.56])


class Comparisons(unittest.TestCase):
    def test_leuven_presets(self):
        cfg = load_config(LOW_NO)
        self.assertIn("lim1", cfg["models"])
        self.assertIn("lim2", cfg["models"])
        self.assertIn("tier2_branching", cfg["models"])
        self.assertNotIn("new", cfg["models"])
        for name, rates, hpald, hpce in [
                ("lim1", [.520771401, 5.727854266], [.50, .50], [0, 0]),
                ("lim2", [1.198045, 9.37], [.85, .50], [.00003, .0125]),
                ("lim2_rcc", [1.198045, 6.12], [.85, .50], [.00003, .0125]),
                ("tier2_branching", [.50, 5.80], [.85, .50], [0, 0])]:
            output = subprocess.check_output([BIN, mechanism(name)], text=True)
            table = pd.read_csv(StringIO(output)).query("T_K == 298")
            np.testing.assert_allclose(table.k16_s, rates)
            np.testing.assert_allclose(table.HPALD_yield, hpald)
            np.testing.assert_allclose(table.HPCE_yield, hpce)

    def test_instrument_specific_sensitivity(self):
        signals = pd.DataFrame({"time_s": [60.,120.,180.], **{k: [2.,5.,4.] for k in COMPARISONS}})
        obs = pd.DataFrame({"time_s": signals.time_s, **{k: [2.,np.nan,4.] for k in COMPARISONS.values()}})
        obs["M_KOH"] = [np.nan,5.,np.nan]
        base = pd.DataFrame(comparison("lim2", signals, obs))
        trace = signals.assign(kind="factor",parameter="k16_C1",reference_input=1.,trial_input=2.,side="trial")
        trace.loc[1, ["OH_cm3", "kOH_s"]] = 10.
        score = pd.DataFrame(sensitivity_scores("lim2", trace, base, obs)).set_index("metric")
        self.assertEqual(score.loc["OH_cm3", "delta_nmae_pp"], 0.)
        self.assertEqual(score.loc["OH_cm3", "n"], 2)
        self.assertEqual(score.loc["kOH_s", "delta_nmae_pp"], 100.)
        self.assertEqual(score.loc["kOH_s", "n"], 1)
        with self.assertRaisesRegex(ValueError, "different observation grid"):
            sensitivity_scores("lim2", trace.iloc[:-1], base, obs)

    def test_all_selected_models_are_plotted(self):
        from plotting.chamber import model_pages
        preferred = ["mcm", "lim1", "m3", "lim2"]
        names = preferred + [f"trial.{i}" for i in range(13)]
        pages = model_pages(names, preferred)
        self.assertEqual(pages[0], preferred)
        self.assertEqual(set().union(*pages), set(names))
        for page in pages:
            self.assertLessEqual(len(page), 6)
            self.assertEqual(page.count("lim2"), 1)
        self.assertEqual(model_pages(names[:5], preferred), [names[:5]])
        self.assertEqual(set().union(*model_pages(names[4:], preferred)), set(names[4:]))

    def test_replot_keeps_unrelated_files_out_of_report(self):
        def draw(folder, *unused):
            (folder / "plots").mkdir()
            (folder / "plots/current.pdf").touch()
        with tempfile.TemporaryDirectory() as d:
            out = Path(d)
            subprocess.run([sys.executable, ROOT / "kiste.py", "--config", ROOT / "config/example.yaml",
                            "--exe", BIN, "--models", "lim2", "--no-plots", "--out", out], check=True)
            (out / "plots").mkdir()
            (out / "plots/previous.pdf").write_text("unrelated")
            with patch("plotting.chamber.plot_run", side_effect=draw):
                replot(out)
            files = json.loads((out / "manifest.json").read_text())["files"]
            self.assertIn("plots/current.pdf", files)
            self.assertNotIn("plots/previous.pdf", files)
            self.assertNotIn("previous.pdf", (out / "report.md").read_text())
            self.assertEqual((out / "plots/previous.pdf").read_text(), "unrelated")
            for name in ("report.md", "report.html"):
                page = (out / name).read_text()
                self.assertIn("no paired measurement scores", page)
                self.assertIn("LIM2", page)
                self.assertIn("current.pdf", page)
                self.assertNotIn("previous.pdf", page)
                self.assertNotIn("scores.csv", page)
                self.assertIn("lim2/timeseries.csv", page)

    def test_comparison_of_shift_and_exchange_responses(self):
        from plotting.shift_exchange import paired_response
        x = np.array([3., 4., 7.])
        a = x + np.array([2., 4., -1.])
        b = x + np.array([1., 2., -.5])
        result = paired_response(x, a, b)
        self.assertAlmostEqual(result["cosine"], 1.)
        self.assertAlmostEqual(result["mismatch_pct"], 50.)
        self.assertAlmostEqual(result["rate_rms"], np.sqrt(7))
        self.assertEqual(result["n"], 3)
        self.assertTrue(np.isnan(paired_response(x, x, a)["mismatch_pct"]))

    def test_lim1_stationary_benchmark(self):
        from plotting.bulk_rates import sb4
        cmd = [BIN.with_name("bulk_scan"), mechanism("lim1"), mechanism("m2"), mechanism("m3")]
        table = pd.read_csv(StringIO(subprocess.check_output(cmd, text=True)))
        self.assertEqual(len(table), 8*91*3)
        a = table.query("model=='lim1' and T_K<=305")
        x, y = sb4(a.T_K, a.ktr_s)
        # Printed S8 coefficients and the full five-state solution differ
        # slightly from the reduced expressions in the original LIM1 SI.
        np.testing.assert_allclose(a.bulk_peeters_weights_s, .62*x+.31*y, rtol=.04)
        np.testing.assert_allclose(a.bulk_york_weights_s, .576*a.bulk_C1_s+.340*a.bulk_C4_s, rtol=2.e-7)
        for column in ["bulk_C1_s","bulk_C4_s","bulk_york_weights_s"]:
            np.testing.assert_array_equal(table[table.model=="m2"][column], table[table.model=="m3"][column])
        with self.assertRaises(ValueError):
            sb4(310, .05)

    def test_worked_model_file(self):
        # Verify the exact Fortran block a reader copies from the guide.
        guide = (ROOT / "readm.md").read_text()
        custom = guide.split("```fortran\n", 1)[1].split("```", 1)[0]
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)/"trial.nml"
            path.write_text(custom)
            table = pd.read_csv(StringIO(subprocess.check_output([BIN, path], text=True)))
            rates = table[table.T_K == 298].set_index("site")
            self.assertAlmostEqual(rates.at["C1","k16_s"], .9)
            self.assertAlmostEqual(rates.at["C4","k16_s"], 9.37)
            self.assertAlmostEqual(rates.at["C1","HPCE_yield"], .2*.0002)
            self.assertAlmostEqual(rates.at["C4","HPCE_yield"], .5*.025)

    def test_hono_and_duration_overrides(self):
        import yaml
        cfg = empty_chamber()
        cfg["chamber"]["hono_cm3"] = 2.e9
        add(cfg, "C5H8", 10., 20., 4.)
        add(cfg, "HPCE1", 50., 42., .04)
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d)
            path = folder / "test.yaml"
            path.write_text(yaml.safe_dump(cfg))
            args = [sys.executable, ROOT/"kiste.py", "--config", path, "--exe", BIN,
                    "--no-plots", "--out", folder, "--duration", "0", "--hono-scale"]
            subprocess.run([*args, "1.5"], check=True)
            trace = pd.read_csv(folder/"lim2/timeseries.csv")
            np.testing.assert_allclose(trace.HONO_cm3, 3.e9)
            events = pd.read_csv(folder/"injections.csv")
            np.testing.assert_allclose(events.duration_s, [0.,42.])
            np.testing.assert_allclose(events.amount_ppb, [4.,.04])
            self.assertEqual(load_config(folder/"settings.yaml")["chamber"]["hono_cm3"],3.e9)
            failure = subprocess.run([*args, "-1"], capture_output=True, text=True)
            self.assertNotEqual(failure.returncode, 0)
            self.assertIn("--hono-scale", failure.stderr)
            pd.testing.assert_frame_equal(trace, pd.read_csv(folder/"lim2/timeseries.csv"))


class Chamber(unittest.TestCase):
    def solve(self, setup, model="lim2"):
        with tempfile.TemporaryDirectory() as d:
            return integrate(mechanism(model), setup, Path(d), BIN, False)

    def test_overlap_pulse_density_and_dilution(self):
        for loss in [0., .002]:
            cfg = empty_chamber()
            cfg["constant"]["DILUTION"] = loss
            for event in [(0, 0, 1.), (37, 173, 3.), (65.5, 116.1, 2.), (93, 0, .9),
                          (100, 0, .3), (600, 0, 1.)]:
                add(cfg, "HPCE1", *event)
            setup = prepare(cfg, ROOT)
            # Exercise breakpoints interior to forcing steps, not only
            # those the Python driver adds to the output grid.
            setup.forcing = setup.forcing[setup.forcing.observed == 1].copy()
            setup.forcing["P"] = np.linspace(1025., 995., len(setup.forcing))
            setup.forcing["T"] = np.linspace(295., 315., len(setup.forcing))
            model = self.solve(setup)
            t = model.time_s.to_numpy()
            expected = np.zeros_like(t)
            for e in setup.events.itertuples():
                since = t - e.start_s
                if e.duration_s == 0:
                    expected += np.where(since >= 0, e.amount_ppb * np.exp(-loss*since), 0.)
                else:
                    active = np.clip(since, 0, e.duration_s)
                    remain = np.exp(-loss*np.maximum(since - e.duration_s, 0))
                    integral = -np.expm1(-loss*active)/loss if loss else active
                    expected += e.amount_ppb/e.duration_s * integral * remain
            np.testing.assert_allclose(model.raw_HPCE1/model.air_cm3*1.e9, expected,
                                       rtol=2.e-7 if loss else 2.e-12, atol=1.e-13)
            np.testing.assert_allclose(model.HPCE1_ppt/1000., expected, rtol=2.e-7)
            self.assertTrue((model.JNO2_s == 0).all())

    def test_forbidden_and_unavailable_inputs(self):
        for name in ["NO", "NO2", "O3", "HONO", "RO2POOL", "EXTSHIFT1", "NOT_A_SPECIES"]:
            with self.subTest(name=name):
                cfg = empty_chamber()
                add(cfg, name, 5, 0, 1.)
                with self.assertRaises(RuntimeError):
                    self.solve(prepare(cfg, ROOT))
        cfg = empty_chamber()
        add(cfg, "C5H8", 590, 12, 1.)
        with self.assertRaises(ValueError):
            prepare(cfg, ROOT)
        cfg = empty_chamber()
        cfg["constant"]["T"] = 321
        with self.assertRaisesRegex(RuntimeError, "280 to 320"):
            self.solve(prepare(cfg, ROOT))

    def test_ro2_pulse_and_feed(self):
        cfg = empty_chamber()
        cfg["species"] = ["CH3O2", "ISOPBO2"]
        add(cfg, "CH3O2", 0, 0, .02)
        add(cfg, "ISOPBO2", 50, 37, .001)
        series = self.solve(prepare(cfg, ROOT))
        self.assertAlmostEqual(series.RO2_cm3[0], series.raw_CH3O2[0])
        self.assertTrue((series.RO2_cm3 >= series.raw_CH3O2).all())
        self.assertGreater(series.raw_ISOPBO2.max(), 0.)

    def test_capture_integrals_are_independent_of_sampling(self):
        cfg = empty_chamber()
        cfg["end_s"] = 100
        cfg["chamber"]["rtol"] = 1.e-6
        cfg["chamber"]["atol"] = .01
        add(cfg, "ZZOH1", 0, 0, 1)
        add(cfg, "ZZOH4", 0, 0, 1)
        # A pulse of allyl is consumed on a nanosecond scale. The
        # 100-second output interval cannot resolve that signal.
        for spacing in [5, 100]:
            cfg["output_step_s"] = spacing
            result = self.solve(prepare(cfg, ROOT)).iloc[-1]
            self.assertEqual(result.cum_F16_C1_ppb, 0)
            for site, product in [("C1", [.85, .14997, .00003]), ("C4", [.5, .4875, .0125])]:
                observed = [result[f"cum_F_{name}_{site}_ppb"] for name in ["HPALD", "DHP", "HPCE"]]
                np.testing.assert_allclose(observed, product, rtol=2.e-8)

    def test_temperature_and_exchange_controls(self):
        def table(name):
            output = subprocess.check_output([BIN, mechanism(name)], text=True)
            return pd.read_csv(StringIO(output)).set_index(["T_K", "site"])
        baseline = table("lim2")
        for case, other in [("C1", "C4"), ("C4", "C1")]:
            control = table("constant_" + case.lower())
            np.testing.assert_allclose(control.xs(case, level=1).k16_s, baseline.loc[(298, case)].k16_s)
            pd.testing.assert_frame_equal(control.xs(other, level=1), baseline.xs(other, level=1))
            pd.testing.assert_frame_equal(control.drop(columns="k16_s"), baseline.drop(columns="k16_s"))
        native = table("native_ratio")
        pd.testing.assert_series_equal(native.Keq_Z_beta, table("mcm").Keq_Z_beta)
        pd.testing.assert_frame_equal(native.drop(columns="Keq_Z_beta"), baseline.drop(columns="Keq_Z_beta"))

    def test_short_study(self):
        p = ROOT / "config/example.yaml"
        cfg = load_config(p)
        cfg.update(end_s=300., events=cfg["events"][:1], species=["all"])
        setup = prepare(cfg, p.parent)
        with tempfile.TemporaryDirectory() as d:
            series = integrate(mechanism("lim2"), setup, Path(d), BIN, True)
            s = pd.read_csv(Path(d) / "sensitivity.csv")
            traces = pd.read_csv(Path(d) / "sensitivity_timeseries.csv")
        self.assertEqual(len(traces), 42 * int(series.observed.sum()))
        self.assertTrue(np.isfinite(traces.select_dtypes("number")).all().all())
        self.assertEqual(set(traces.side), {"minus", "plus", "trial"})
        self.assertEqual(list(traces.columns[6:]), [*COMPARISONS, "HPALD1_ppb", "HPALD4_ppb", "HPCE1_ppt", "HPCE4_ppt"])
        for side, field in [("minus", "low_mean"), ("plus", "high_mean")]:
            rows = traces.query("kind == 'rate_1pct' and parameter == 'k16_C1' and side == @side")
            means = s.query("kind == 'rate_1pct' and parameter == 'k16_C1'").set_index("metric")
            np.testing.assert_allclose(rows.iloc[:,6:].mean(), means.loc[rows.columns[6:], field])
        self.assertEqual(len(series.filter(regex="^raw_").columns), 616)
        self.assertEqual(len(set(n for n in s.metric if n.startswith("raw_"))), 616)
        self.assertGreater(series.HPCE4_ppt.max(), 0)
        self.assertTrue((series.filter(regex="^raw_") >= 0).all().all())
        self.assertTrue(np.isfinite(s[["baseline_mean", "low_mean", "high_mean"]]).all().all())
        one = s[(s.parameter == "k16_C1") & (s.kind == "rate_1pct") & (s.metric == "k16_C1_s")]
        self.assertAlmostEqual(one.response_pct.item(), 1.)
        zero = s[(s.parameter == "HPCE_from_gamma_C4") & (s.kind == "gamma5_off") & (s.metric == "HPCE4_ppt")]
        self.assertAlmostEqual(zero.response_pct.item(), -100.)
        self.assertTrue((s[s.baseline_mean == 0].response_pct.isna()).all())
        np.testing.assert_allclose(series.F_HPALD_C1 / .85, series.F_HPCE_C1 / .00003, rtol=1.e-11)
        np.testing.assert_allclose(series.F_DHP_C4 / .4875, series.F_HPCE_C4 / .0125, rtol=1.e-11)

    @unittest.skipUnless(list((ROOT.parent / "Novelli_data/TYRE-HH66_8cff").rglob("2016-07-20*.edf")),
                         "External SAPHIR dataset is not installed")
    def test_saphir(self):
        cfg = load_config(LOW_NO)
        setup = prepare(cfg, LOW_NO.parent)
        self.assertEqual(setup.day, "20 July 2016")
        self.assertEqual(setup.edf_sha256, "fe947d906ba755ad4c4fbe2ef2cfb14c7415e4811917319ca57bbcb4346197bb")
        np.testing.assert_allclose(setup.events.amount_ppb, [4.8240344366, 5.1915575271, 5.53556756289])
        np.testing.assert_allclose(setup.events.start_s, [30720, 38100, 45410])
        self.assertEqual(setup.forcing.observed.sum(), 385)
        series = self.solve(setup)
        score = comparison("lim2", series, setup.observations)
        self.assertEqual([x["n"] for x in score], [314, 209, 158, 146, 12, 12, 385])
        np.testing.assert_allclose(series.loc[series.observed == 1, "NO_ppb"], setup.observations.M_NO)
        self.assertTrue((series[series.time_s >= 54000].JNO2_s == 0).all())
        self.assertTrue((series[series.time_s < 26160].JNO2_s == 0).all())
        self.assertGreater(series.HPCE4_ppt.max(), series.HPCE1_ppt.max())
        by_window, products = interval_diagnostics(setup, {"lim2": series})
        self.assertEqual(len(products), 3)
        self.assertEqual(len(by_window), 21)
        self.assertEqual(by_window.groupby("metric").n.sum().to_dict(), {row["metric"]: row["n"] for row in score})
        self.assertTrue(products.HPCE_fraction_of_products.between(.00003, .0125).all())
        for tag in ["C1", "C4"]:
            gross = products[[f"{name}_{tag}_ppb" for name in ("F_HPALD", "F_DHP", "F_HPCE", "F_unassigned")]].sum(axis=1)
            np.testing.assert_allclose(gross, products[f"F16_{tag}_ppb"], rtol=2.e-8)
        tier = prepare({**cfg, "doses": "tier2"}, LOW_NO.parent)
        np.testing.assert_allclose(tier.events.start_s, [30930, 38130, 45330])
        np.testing.assert_allclose(tier.events.duration_s, 0)
        log = prepare({**cfg, "doses": "logged"}, LOW_NO.parent)
        np.testing.assert_allclose(log.events.amount_ppb, [4.3, 4., 4.])

    def test_other_chamber_days(self):
        if not all(list((ROOT.parent / "Novelli_data").glob(f"*_*/*/*/2016-07-{d}*.edf")) for d in (18, 19)):
            self.skipTest("Supplementary SAPHIR datasets are not installed")
        for d, n, starts in [(18, 320, [36000,43220,50060]), (19, 360, [30720,38580,48120])]:
            cfg = load_config(LOW_NO.with_name(f"novelli_{d}.yaml"))
            setup = prepare(cfg, LOW_NO.parent)
            self.assertEqual(setup.day, f"{d} July 2016")
            self.assertEqual(setup.forcing.observed.sum(), n)
            np.testing.assert_allclose(setup.events.start_s, starts)
            self.assertTrue(setup.settings["hold_no"])
            closed = setup.forcing.query("observed == 1 and illuminated == 0")
            self.assertEqual(len(closed), 3 if d==18 else 0)


if __name__ == "__main__":
    unittest.main()
