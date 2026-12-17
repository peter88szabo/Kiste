"""Independent checks for the extra calculations and the typesetting package."""
from pathlib import Path
import tempfile
import unittest
from zipfile import ZipFile

import numpy as np
import pandas as pd

from tools.pack_paper import inputs, pack
from tools.paper_assets import PAPER, assets
from tools.peroxy_fates import SPECIES, losses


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
        self.assertEqual(assets(), (PAPER / "tables.tex").read_text())

    def test_portable_source(self):
        with tempfile.TemporaryDirectory() as folder:
            out = Path(folder) / "kiste.zip"
            pack(out)
            with ZipFile(out) as z:
                self.assertIsNone(z.testzip())
                self.assertEqual(len(z.namelist()), 15)
                for name, file in inputs():
                    self.assertTrue(name in {"kiste.tex", "tables.tex"} or
                                    (name.startswith("figures/") and name.endswith(".pdf")))
                    self.assertEqual(z.read(name), file.read_bytes())
