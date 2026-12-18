"""Independent Case I anchors, temperature laws and sensitivity controls."""
from io import StringIO
import math
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import pandas as pd

from tools.audit_case_i import DEFAULT, audit, eckart
from tools.case_i import SETTINGS, design, distance_rows, gc_means, model, verify, windows
from tools.case_i_geometry import audit as inspect_geometry, rmsd
from tools.effect_design import TARGETS
from kiste import ROOT, mechanism
from kiste_io import COMPARISONS

EXE = Path(os.environ.get("KISTE_EXE", ROOT/"build/kiste")).resolve()


def rates(body):
    with TemporaryDirectory() as work:
        path = Path(work)/"kinetics.nml"
        path.write_text(body)
        result = subprocess.check_output([EXE, path], text=True)
    return pd.read_csv(StringIO(result)).set_index(["T_K", "site"])


class Source(unittest.TestCase):
    def test_rigid_alignment_and_hydrogen_labels(self):
        atoms = np.random.default_rng(42).normal(size=(17, 3))
        rotated = atoms @ np.array([[0., 1., 0.], [-1., 0., 0.], [0., 0., 1.]]) + [2., 4., 5.]
        rotated[[8, 9, 13, 14, 15]] = rotated[[9, 8, 14, 15, 13]]
        proper, mirror = rmsd(atoms, rotated)
        self.assertLess(proper, 1.e-12)
        self.assertGreater(mirror, .1)
        proper, mirror = rmsd(atoms, -rotated)
        self.assertLess(mirror, 1.e-12)
        self.assertGreater(proper, .1)

    @unittest.skipUnless((DEFAULT/"Some_files/cartesian coordinates.docx").is_file(),
                         "Private Case I coordinates are optional")
    def test_geometry_inventory(self):
        self.assertEqual(inspect_geometry(DEFAULT), [56, 17, 7])

    def test_components_use_the_gc_samples(self):
        obs = pd.DataFrame(dict(time_s=[1, 2, 3], M_MVK_MACR_GCFID=[5., np.nan, 7.]))
        data = pd.DataFrame(dict(time_s=[1, 2, 3], observed=[1, 1, 1], MVK_ppb=[1., 9., 3.],
                                 MACR_ppb=[3., 9., 3.], ISOPOOH_ppb=[2., 9., 2.],
                                 PRODUCT_ppb=[6., 27., 8.]))
        self.assertEqual(gc_means(obs, data), dict(n=2, observed_mean_ppb=6., MVK_ppb=2.,
                                                  MACR_ppb=3., ISOPOOH_ppb=2., PRODUCT_ppb=7.))
        data.loc[0,"PRODUCT_ppb"] = 4.
        with self.assertRaises(AssertionError):
            gc_means(obs, data)

    def test_m3_separation_is_not_a_difference_of_errors(self):
        def frame(y):
            return pd.DataFrame(dict(time_s=[0,1,2], observed=[0,1,1],
                                     **{k: [999.,y,999.] for k in COMPARISONS}))

        obs = pd.DataFrame(dict(time_s=[1,2], **{k:[10.,np.nan] for k in COMPARISONS.values()}))
        for row in distance_rows(obs, frame(12.), frame(8.), frame(11.)):
            self.assertEqual(row["n"], 1)
            self.assertEqual(row["previous_error_pct"], row["m3_error_pct"])
            self.assertAlmostEqual(row["previous_to_m3_pct"], 100/3)
            self.assertAlmostEqual(row["eckart_to_m3_pct"], 100/12)
            self.assertEqual(row["update_over_m3_pct"], 25.)

    def test_interval_boundaries_and_mask(self):
        from types import SimpleNamespace
        obs = pd.DataFrame(dict(time_s=[1, 2, 3, 4],
                                **{k: [2., np.nan, 3., -2.] for k in COMPARISONS.values()}))
        setup = SimpleNamespace(observations=obs,
                              events=pd.DataFrame(dict(species=["C5H8", "NO", "C5H8"], start_s=[1, 2, 3])))
        def frame(y):
            return pd.DataFrame(dict(time_s=[1, 2, 3, 4], observed=[1]*4,
                                     **{k: [y, 1000., y, y] for k in COMPARISONS}))
        rows = pd.DataFrame(windows(setup, frame(1.), frame(2.), frame(3.)))
        pair = rows[rows.metric == "OH_cm3"]
        np.testing.assert_array_equal(pair.n, [1, 2])
        np.testing.assert_allclose(pair.obs_abs_sum, [2., 5.])
        np.testing.assert_allclose(pair.m3_abs_sum, [1., 2.])
        np.testing.assert_allclose(pair.delta_nmae_pp, [50., 0.])
        with self.assertRaises(ValueError):
            list(distance_rows(obs, frame(0.), frame(2.), frame(3.)))

    def test_partition_weights_and_energy_zero(self):
        for reference in (0., -.001, .001):
            # Two equal reactants, two TSs, barriers of RT ln(2) and RT ln(4).
            b = math.log(2) * 592 / 627509
            _, parts = eckart([b, 2*b], [0., 0.], [3., 5.], reference, 592., 4.)
            np.testing.assert_allclose(parts, [3., 2.5])
        with self.assertRaises(ValueError):
            eckart([0., .1], [0.], [2.], 0., 592., 4.)
        for coefficient, temperature in [(math.nan, 592.), (0., 592.), (2., 0.), (2., math.inf)]:
            with self.assertRaises(ValueError):
                eckart([0.], [0.], [coefficient], 0., temperature, 4.)

    @unittest.skipUnless((DEFAULT/"Some_files/rate_w_jnh_comments_7feb.xlsx").is_file(),
                         "Private Case I workbook is optional")
    def test_local_source(self):
        self.assertEqual(audit(DEFAULT), (1.198045, .005))

    @unittest.skipUnless((ROOT/"results/effects/case_i.csv").is_file(),
                         "No archived Case I chamber comparisons")
    def test_case_i_archive(self):
        verify(ROOT/"results")


@unittest.skipUnless(EXE.is_file(), "Build the Fortran solver first")
class Controls(unittest.TestCase):
    def test_anchors_and_temperature_profiles(self):
        for target in TARGETS:
            frame = rates(mechanism(target).read_text()).xs("C1", level="site")
            t = frame.index.to_numpy(dtype=float)
            f = lambda T: np.exp(-8591/T + 1.027e8/T**3)
            np.testing.assert_allclose(frame.k16_s, 1.198045*f(t)/f(298.), rtol=6e-10)
            np.testing.assert_allclose(frame.Keq_Z_beta, .005*np.exp(1653*(1/298. - 1/t)), rtol=6e-10)
        default = rates(mechanism("lim2").read_text())
        for control in ("constant_c1", "constant_c4", "lim2_fig3", "lim2_shift", "lim2_no_hpce", "native_ratio"):
            trial = rates(mechanism(control).read_text())
            if control != "native_ratio":
                np.testing.assert_allclose(trial.Keq_Z_beta, default.Keq_Z_beta)
            if control.startswith("constant"):
                np.testing.assert_allclose(trial.loc[298].k16_s, default.loc[298].k16_s)
            else:
                np.testing.assert_allclose(trial.k16_s, default.k16_s)

    def test_controls_preserve_every_other_reaction_group(self):
        inputs = design()
        self.assertEqual(len(set(inputs.values())), 2*len(SETTINGS))
        for target in TARGETS:
            base = rates(model(target, "eckart"))
            low = base.xs("C1", level=1)
            t = low.index.to_numpy()
            for s in SETTINGS:
                test = rates(inputs[target, s])
                pd.testing.assert_frame_equal(test.xs("C4", level=1), base.xs("C4", level=1))
                cols = base.columns.difference(["k16_s", "Keq_Z_beta"])
                pd.testing.assert_frame_equal(test[cols], base[cols])
                change = test.xs("C1", level=1)
                k = .77 if s in ("previous", "equilibrium_only") else 1.198045
                np.testing.assert_allclose(change.k16_s, low.k16_s*k/1.198045, rtol=2e-9)
                expected = {"sheet3": .004610602460793726, "sheet4": .004018646190309413}.get(s, .005)
                if s in ("previous", "rate_only"):
                    expected = 2.14*np.exp(-1653/t)
                elif s != "constant_K":
                    expected *= np.exp(1653*(1/298.-1/t))
                np.testing.assert_allclose(change.Keq_Z_beta, expected, rtol=2e-9)

    def test_vanthoff_is_independent_for_case_ii(self):
        raw = mechanism("lim2-rcc").read_text()
        trial = rates(raw.replace("equilibrium='rcc'", "equilibrium='vanthoff', keq_298=0.01, dh_over_r_k=-400"))
        pd.testing.assert_frame_equal(trial.xs("C1", level=1), rates(raw).xs("C1", level=1))
        second = trial.xs("C4", level=1)
        np.testing.assert_allclose(second.Keq_Z_beta, .01*np.exp(-400*(1/298.-1/second.index)), rtol=6e-10)
