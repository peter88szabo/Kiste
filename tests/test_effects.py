"""Independent kinetic and accounting tests for the two LIM2 calculations."""
from io import StringIO
from itertools import permutations
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import numpy as np
import pandas as pd

from kiste import ROOT, mechanism
from kiste_io import Inputs
from tools.chamber_grid import inputs
from tools.effect_analysis import allocations, main
from tools.effect_design import CASES, PAIR, TARGETS, REFERENCES, design, groups, resolved, switches
from tools.effect_view import OUTPUT, render

EXE = Path(os.environ.get("KISTE_EXE", ROOT/"build/kiste")).resolve()


def rates(body):
    with tempfile.TemporaryDirectory() as work:
        path = Path(work)/"test.nml"
        path.write_text(body)
        table = subprocess.check_output([EXE, path], text=True)
    return pd.read_csv(StringIO(table)).set_index(["T_K", "site"])


class Design(unittest.TestCase):
    def test_chamber_grid_inputs(self):
        events = pd.DataFrame(dict(start_s=[10., 20.], duration_s=[1., 5.], amount_ppb=[5., 8.],
                                   nominal_ppb=[3., 4.]))
        base = Inputs(pd.DataFrame(), pd.DataFrame(), events, {"hono_cm3": 3.e9}, [])
        trial = inputs(base, .25, 1.5)
        np.testing.assert_array_equal(trial.events.amount_ppb, [3.5, 5.])
        np.testing.assert_array_equal(trial.events.duration_s, events.duration_s)
        np.testing.assert_array_equal(trial.events.start_s, events.start_s)
        self.assertEqual(trial.settings["hono_cm3"], 4.5e9)
        self.assertEqual(base.settings["hono_cm3"], 3.e9)
        np.testing.assert_array_equal(base.events.amount_ppb, [5., 8.])
        with self.assertRaises(ValueError):
            inputs(base, 1.5, 1.)

    def test_complete_order_average(self):
        names = ("shift", "equilibrium", "exchange")

        def model(active):
            i = "shift" in active or "shift_I" in active
            j = "shift" in active or "shift_II" in active
            k = "equilibrium" in active or "equilibrium_I" in active
            l = "equilibrium" in active or "equilibrium_II" in active
            x = "exchange" in active
            return np.array([3*i + 4*j - 9*x + 7*i*j*k + 2*l*x, abs(i-2*j+k*l-x)], dtype=float)

        results = {(part, site, order): value for part, site, order, value in allocations(names, model)}
        for part in names:
            full = []
            case_i, case_ii = [], []
            for ordering in permutations(names):
                before = set(ordering[:ordering.index(part)])
                full.append(model(before | {part})-model(before))
                if part != "exchange":
                    for case, other in [("I", "II"), ("II", "I")]:
                        after = before | {part+"_"+case}
                        (case_i if case == "I" else case_ii).append(model(after)-model(before))
                        (case_i if other == "I" else case_ii).append(model(before | {part})-model(after))
            np.testing.assert_allclose(results[part, "both", "average"], np.mean(full, axis=0), atol=1e-14)
            if part != "exchange":
                for case, contributions in zip(CASES, (case_i, case_ii)):
                    np.testing.assert_allclose(results[part, case, "average"], np.mean(contributions, axis=0),
                                               atol=1e-14)
            np.testing.assert_allclose(results[part, "both", "first"], model({part})-model(set()))
            np.testing.assert_allclose(results[part, "both", "last"], model(names)-model(set(names)-{part}))

    def test_all_model_keys(self):
        files, keys = design()
        for ref in REFERENCES:
            order = groups(ref)
            expected = 2 ** len(order) * (1 + sum(g in PAIR for g in order))
            self.assertEqual(len(set(switches(ref))), expected)
            for target in TARGETS:
                for flags in switches(ref):
                    self.assertEqual(files[keys[target, ref, flags]], resolved(ref, target, flags))
        self.assertEqual(len(set(files.values())), len(files))

    @unittest.skipUnless((ROOT/"results/effects/effects.csv").is_file(), "No archived factor study")
    def test_aggregate_results(self):
        main(ROOT/"results", check=True)

    @unittest.skipUnless(OUTPUT.is_file(), "No archived comparison page")
    def test_interactive_results(self):
        source = render(ROOT/"results/effects")
        self.assertEqual(source, OUTPUT.read_text())
        block = source.split('<script id="data" type="application/json">')[1].split('</script>')[0]
        db = json.loads(block)
        from tools.case_i import design as case_i_design
        self.assertEqual(len(db["grid"]), 25)
        for target in TARGETS:
            for position, dose in [("1/0", "logged"), ("1/1", "koh")]:
                for name in (target, target+"_previous"):
                    np.testing.assert_allclose(db["grid"][position][name], db["runs"][dose][name][:8],
                                               rtol=2.e-10)
        self.assertEqual(len(db["case_i"]), 7)
        self.assertEqual(len(db["distances"]), 28)
        for key, block in db["distances"].items():
            dose, target, signal = key.split("/")
            self.assertEqual(len(block), 4)
            self.assertEqual(block[0][0], sum(b[0] for b in block[1:]))
            idx = list(db["signals"]).index(signal)
            expected = [db["runs"][dose][n][idx] for n in ("m3", target+"_previous", target)]
            np.testing.assert_allclose(block[0][1:4], expected, rtol=2.e-9)
        for (target, setting), body in case_i_design().items():
            model = f"{target}_{setting}"
            self.assertEqual(db["models"][model], body)
            for block in db["runs"].values():
                self.assertIn(model, block)
                if setting == "eckart":
                    np.testing.assert_allclose(block[model], block[target], rtol=2.e-10)
        for key, entries in db["effects"].items():
            dose, target, ref = key.split("/")
            diff = np.subtract(db["runs"][dose][target], db["runs"][dose][ref])
            terms = [v.get("both_average", v.get("both_initial")) for v in entries.values()]
            np.testing.assert_allclose(np.sum(terms, axis=0), diff, atol=1e-8)
            for name in db["index"][target+"/"+ref].values():
                self.assertIn(name, db["runs"][dose])
                self.assertTrue(db["models"][name].lstrip().startswith("&mechanism"))


@unittest.skipUnless(EXE.is_file(), "Compile the solver for the namelist tests")
class MechanismInputs(unittest.TestCase):
    def test_temperature_and_aliases(self):
        for target, aliases, shifts, eq in (
                ("lim2-ucc", ("lim2", "lim2_ucc"), [3.14, 5.82, 7.85, 9.37, 14.02, 18.68, 32.56],
                 [7.53, 8.70, 9.33, 9.72, 10.66, 11.37, 12.87]),
                ("lim2-rcc", ("lim2_rcc",), [2.10, 3.82, 5.13, 6.12, 9.12, 12.10, 21.01],
                 [7.61, 8.81, 9.45, 9.85, 10.81, 11.54, 13.07])):
            table = rates(mechanism(target).read_text())
            c4 = table.xs("C4", level=1).drop(index=300)
            np.testing.assert_allclose(c4.k16_s, shifts)
            np.testing.assert_allclose(1000*c4.Keq_Z_beta, eq)
            for name in aliases:
                self.assertEqual(mechanism(name).stem, name)
                pd.testing.assert_frame_equal(rates(mechanism(name).read_text()), table)

    def test_identical_endpoints_and_preserved_equilibrium(self):
        for ref in REFERENCES:
            original = rates(mechanism(ref).read_text())
            for target in TARGETS:
                end = rates(mechanism(target).read_text())
                actual = rates(resolved(ref, target, groups(ref)))
                pd.testing.assert_frame_equal(actual, end, rtol=2.e-9, atol=1.e-14)
                same = ["k16_s", "Keq_Z_beta", "HPALD_yield", "diHPCARP_yield", "HPCE_yield", "kDHP_s"]
                initial = rates(resolved(ref, target, ()))
                pd.testing.assert_frame_equal(initial[same], original[same], rtol=2.e-9)
                if "exchange" in groups(ref):
                    trial = rates(resolved(ref, target, {"exchange"}))
                    pd.testing.assert_frame_equal(initial, trial, rtol=2.e-9)
                for case, site in zip(CASES, ("C1", "C4")):
                    s = rates(resolved(ref, target, {"shift_"+case}))
                    k = rates(resolved(ref, target, {"equilibrium_"+case}))
                    pd.testing.assert_series_equal(s.Keq_Z_beta, initial.Keq_Z_beta)
                    pd.testing.assert_series_equal(k.k16_s, initial.k16_s)
                    for frame, field in ((s, "k16_s"), (k, "Keq_Z_beta")):
                        for family in ("C1", "C4"):
                            chosen = end if family == site else initial
                            np.testing.assert_allclose(frame.xs(family, level=1)[field],
                                                       chosen.xs(family, level=1)[field])

    def test_fixed_net_epoxide_and_selectivity(self):
        for ref in ("m1", "lim1", "m3"):
            base = rates(mechanism("lim2-ucc").read_text())
            for i, site in enumerate(("C1", "C4")):
                body = resolved(ref, "lim2-ucc", groups(ref), test="old_hpald", site=CASES[i])
                table = rates(body)
                for field in ("HPCE_yield", "k_capture_cm3_s", "k16_s", "Keq_Z_beta"):
                    pd.testing.assert_series_equal(table[field], base[field])
                np.testing.assert_allclose(table.xs(site, level=1).HPALD_yield, REFERENCES[ref].hpald[i])
                np.testing.assert_allclose(table.unassigned_yield, 0)
                for test in ("alpha90", "gamma10"):
                    trial = rates(resolved(ref, "lim2-ucc", groups(ref), test=test, site=CASES[i]))
                    for field in ("HPCE_yield", "k_capture_cm3_s", "k16_s", "Keq_Z_beta"):
                        pd.testing.assert_series_equal(trial[field], base[field])
                    np.testing.assert_allclose(trial.filter(regex="_yield$").sum(axis=1), 1.0)
