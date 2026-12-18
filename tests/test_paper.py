"""Independent checks for the extra calculations and the typesetting package."""
from pathlib import Path
import tempfile
import unittest
from zipfile import ZipFile

import numpy as np
import pandas as pd

from tools.channel_budget import diagnostics, interval_sum
from tools.pack_paper import inputs, pack
from tools.paper_assets import PAPER, assets
from tools.peroxy_fates import SPECIES, exposure, losses
from tools.reaction_budget import REACTIONS, at_samples, checked_rates, difference, stoichiometry


class ChannelBudget(unittest.TestCase):
    def test_flux_multiplicity_and_integration(self):
        sides = stoichiometry()
        self.assertEqual(sides[1,0,13-1], 2)
        self.assertEqual(sides[0,0,1953-1], 1)
        self.assertEqual(sides[1,0,1951-1], 1)
        self.assertEqual(sides[1,2,431-1], 1)
        self.assertEqual(sides[0,0,1736-1], 1)
        self.assertEqual(sides[1,0,1736-1], 1)
        test = np.zeros(REACTIONS+8)
        test[1] = 3.
        test[8+13-1] = 1.5
        checked_rates(test, [0.], sides)
        test[1] -= .1
        with self.assertRaises(ValueError):
            checked_rates(test, [0.], sides)
        # Integral of t from 2 to t is 0, 6, 48, respectively.
        self.assertAlmostEqual(at_samples([2.,4.,10.], [2.,4.,10.], [True,False,True]), 24.)

    def test_paired_oh_identity(self):
        ref = pd.Series(dict(mean_OH=4., P_water=2., P_HONO=3., P_NO_HO2=20., P_beta=1.,
                             P_HPALD=2., P_DHP=3., P_HPCE=.1, P_other=9., D=.1, k_loss_s=10.,
                             k_isoprene_s=4., k_ISOPOOH_s=.5, k_other_s=5.5))
        target = ref.copy()
        target[["mean_OH","P_HPALD","k_loss_s","k_isoprene_s"]] = [5.,7.,9.,3.]
        diff = difference(target, ref)
        self.assertEqual(diff["total"], 1.)
        self.assertAlmostEqual(diff["loss_isoprene"],4.5/9.5)
        self.assertAlmostEqual(diff["P_HPALD"],5./9.5)

    def test_selectivity_and_pairing(self):
        # A nonuniform grid, with the largest GC contribution at a time
        # without an observation. Constant sources give exact integrals.
        t = np.array([3., 5., 13.])
        obs = pd.DataFrame(dict(time_s=t, M_MVK_MACR_GCFID=[.2, np.nan, .8]))
        x = pd.DataFrame(dict(time_s=t, air_cm3=1.e19, T_K=300., NO_ppb=1.5, HO2_cm3=2.e8,
                              MVK_ppb=[.4, 4., .8], MACR_ppb=.3, ISOPOOH_ppb=.1,
                              PRODUCT_ppb=[.8, 4.4, 1.2]))
        for i in [1, 4]:
            x[f"JHPALD_C{i}_s"] = .01
            x[f"HPALD{i}_ppb"] = i
            x[f"kDHP_C{i}_s"] = 2.
            x[f"diHPCARP{i}_cm3"] = i*1.e8
            for name in ("F_HPCE", "F16"):
                x[f"{name}_C{i}"] = i*1.e7
                x[f"cum_{name}_C{i}_ppb"] = (t-2)*i*.001
        s = diagnostics(x, obs)
        self.assertEqual(s["n_gc"], 2)
        self.assertAlmostEqual(s["GC_MVK_ppb"], .6)
        self.assertAlmostEqual(s["GC_PRODUCT_ppb"], 1.)
        self.assertAlmostEqual(s["OH_photo"], .75)
        self.assertAlmostEqual(s["OH_DHP"], 1.)
        self.assertAlmostEqual(s["OH_HPCE"], .05)
        self.assertAlmostEqual(s["OH_selected"], 1.80)
        self.assertAlmostEqual(s["CO_selected"], 1.70)
        self.assertAlmostEqual(s["OH_HO2_NO"], 10*3.45e-12*np.exp(.9)*1.5*2.e8)
        self.assertAlmostEqual(s["grid_F16_C4"], s["solver_F16_C4"])
        self.assertAlmostEqual(interval_sum(t, t), 80.)
        with self.assertRaises(ValueError):
            interval_sum(t[::-1], t)
        with self.assertRaises(ValueError):
            diagnostics(x, obs.assign(M_MVK_MACR_GCFID=np.nan))
        with self.assertRaises(AssertionError):
            diagnostics(x, obs.assign(time_s=t+2))


class PrimaryLossBudget(unittest.TestCase):
    def example(self, m0=False):
        # A controlled mixture with prescribed Z shift fluxes and a variable
        # integration grid. Total volume and individual radical counts are
        # independent of time. k16 is zero in M0.
        k1, k4 = (0., 0.) if m0 else (.5, 2.)
        t = np.array([0., 2., 10.])
        data = pd.DataFrame(dict(time_s=t, T_K=300., air_cm3=1.e19, NO_ppb=1.,
                                 raw_NO=1.e10, raw_NO3=1.e7, raw_HO2=1.e8, HO2_cm3=1.e8,
                                 RO2_cm3=1.e9, RO2_C1_cm3=6.e6, RO2_C4_cm3=15.e6,
                                 k16_C1_s=k1, k16_C4_s=k4, F16_C1=3.e6*k1, F16_C4=6.e6*k4,
                                 cum_F16_C1_ppb=t*3.e-4*k1, cum_F16_C4_ppb=t*6.e-4*k4))
        for i, species in enumerate(SPECIES):
            data["raw_"+species] = (i+1) * 1.e6
        return data

    def test_loss_terms_and_pool_definition(self):
        six, seven = losses(self.example(), "lim2")
        self.assertAlmostEqual(six["H16_ppb"], .0135)
        self.assertAlmostEqual(six["H16_quadrature_error_pct"], 0)
        self.assertAlmostEqual(seven["H16_ppb"], six["H16_ppb"])
        self.assertAlmostEqual(seven["H15_ppb"], six["H15_ppb"])
        self.assertAlmostEqual(seven["NO_ppb"], 28.e6 * 2.7e-12 * np.exp(360/300) * 1.e10 * 1.e-9)
        self.assertAlmostEqual(seven["NO3_ppb"], 28.e6 * 2.3e-12 * 1.e7 * 1.e-9)
        self.assertAlmostEqual(seven["HO2_ppb"], 28.e6 * 2.91e-13 * np.exp(1300/300) * .706 * 1.e8 * 1.e-9)
        self.assertAlmostEqual(seven["RO2_ppb"] - six["RO2_ppb"], 7.e6 * 2.65e-12)
        self.assertLess(seven["shift_fraction"], six["shift_fraction"])
        self.assertAlmostEqual(six["H15_ppb"],
                               1.e-9 * (1.04e11*np.exp(-9746/300)*2.e6 + 1.88e11*np.exp(-9752/300)*5.e6))

    def test_isomer_exposure(self):
        x = self.example().assign(Keq_C1=[1., 1., 2.], Keq_C4=1.5)
        first, second = exposure(x, "lim2")
        self.assertAlmostEqual(first["beta_ppb_s"], .002)
        self.assertAlmostEqual(first["K_beta_weighted"], 1.4)
        self.assertAlmostEqual(first["Z_over_Zeq"], 1.5/1.4)
        self.assertAlmostEqual(first["F16_grid_ppb"], .0015)
        self.assertAlmostEqual(second["Z_over_Zeq"], .8)
        self.assertAlmostEqual(second["k16_Z_weighted_s"], 2.)
        self.assertEqual(list(exposure(x, "m0")), [])
        with self.assertRaises(ValueError):
            list(exposure(x.assign(Keq_C4=0), "m3"))

    def test_no_isomerization_and_bad_inputs(self):
        for x in losses(self.example(m0=True), "m0"):
            self.assertEqual(x["shift_fraction"], 0)
            self.assertTrue(np.isnan(x["H16_quadrature_error_pct"]))
        with self.assertRaises(ValueError):
            list(losses(self.example().iloc[::-1], "lim2"))
        with self.assertRaises(ValueError):
            list(losses(self.example(), "unknown"))
        x = self.example()
        x.raw_ISOPAO2 *= 2
        with self.assertRaises(AssertionError):
            list(losses(x, "lim2"))


@unittest.skipUnless((PAPER / "kiste.tex").exists(), "The portable solver archive omits the paper")
class Paper(unittest.TestCase):
    def test_reference_tables(self):
        source = assets()
        self.assertEqual(source, (PAPER / "tables.tex").read_text())
        panel = source.split(r"\CaseIMthreeRows", 1)[1].split(r"\newcommand", 1)[0]
        self.assertIn("OH & ", panel)
        self.assertIn("Product sum & ", panel)
        self.assertNotIn("previous & ", panel)

    def test_portable_source(self):
        with tempfile.TemporaryDirectory() as folder:
            out = Path(folder) / "kiste.zip"
            pack(out)
            with ZipFile(out) as z:
                self.assertIsNone(z.testzip())
                self.assertCountEqual(z.namelist(), [name for name, _ in inputs()])
                for name, file in inputs():
                    self.assertTrue(name in {"kiste.tex", "tables.tex"} or
                                    (name.startswith("figures/") and name.endswith(".pdf")))
                    self.assertEqual(z.read(name), file.read_bytes())
