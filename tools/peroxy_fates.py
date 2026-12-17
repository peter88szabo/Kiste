"""Independent first-generation loss budget on the saved SAPHIR minute grid.

This diagnostic is for the named York-based presets on 20 July. It does not
modify the solver, extend the RO2 pool, or apply the measurement interference
operator to the chemical HO2 and RO2 concentrations.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

MODELS = ("mcm", "novelli_mcm", "m0", "m1", "m2", "m3", "lim1", "lim2", "lim2_ucc")
# E, beta, Z for the two terminal families, then the minor 3,4 adduct.
SPECIES = ("ISOPAO2", "ISOPBO2", "CISOPAO2", "ISOPCO2", "ISOPDO2", "CISOPCO2", "ISOP34O2")
# Summed RO2 permutation coefficients from York reactions 290–292, 347–348,
# 1932–1934, 396–398, 434–436, 1937–1939 and 1592–1594, in that order.
PERMUTATION = 1.e-12 * np.array([2.4, 0.8, 2.4, 2.0, 2.9, 2.0, 2.65])


def losses(x, model):
    """Return one row per pool. Integrals are ppbv equivalent over the window."""
    if model not in MODELS:
        raise ValueError(f"No loss inventory defined for {model}")
    t = x.time_s.to_numpy()
    if len(t) < 2 or not (np.diff(t) > 0).all():
        raise ValueError("Loss integration needs increasing sample times")
    dt = np.diff(t)
    weights = (np.r_[0., dt] + np.r_[dt, 0.]) * 0.5e9 / x.air_cm3.to_numpy()
    ro = x[["raw_" + name for name in SPECIES]].to_numpy()
    np.testing.assert_allclose(ro[:, :3].sum(axis=1), x.RO2_C1_cm3, rtol=1.e-10)
    np.testing.assert_allclose(ro[:, 3:6].sum(axis=1), x.RO2_C4_cm3, rtol=1.e-10)
    np.testing.assert_allclose(x.raw_HO2, x.HO2_cm3, rtol=1.e-10)
    np.testing.assert_allclose(x.raw_NO, x.NO_ppb * x.air_cm3 * 1.e-9, rtol=1.e-10)
    np.testing.assert_allclose(ro[:, 2] * x.k16_C1_s, x.F16_C1, rtol=1.e-10)
    np.testing.assert_allclose(ro[:, 5] * x.k16_C4_s, x.F16_C4, rtol=1.e-10)
    T = x.T_K
    # All seven species share these total loss coefficients. Sum both NO
    # channels (nitrate and alkoxy). The unscaled constants come from
    # src/constants_mcm.f90. York multiplies KRO2HO2 by 0.706.
    k_no = 2.7e-12 * np.exp(360 / T) * x.raw_NO
    k_ho2 = 0.706 * 2.91e-13 * np.exp(1300 / T) * x.raw_HO2
    k_no3 = 2.3e-12 * x.raw_NO3
    # York 1582 and 1583 are disabled in M0. The secondary C524O2 shift
    # is outside both definitions of the first-generation pool.
    f15 = 1.04e11 * np.exp(-9746 / T) * ro[:, 1] + 1.88e11 * np.exp(-9752 / T) * ro[:, 4]
    if model == "m0":
        f15 *= 0.
    f16 = x.F16_C1 + x.F16_C4
    cumulative = x.cum_F16_C1_ppb + x.cum_F16_C4_ppb
    reference = cumulative.iloc[-1] - cumulative.iloc[0]
    for count in (6, 7):
        pool = ro[:, :count].sum(axis=1)
        terms = dict(H16=f16, H15=f15, NO=pool*k_no, HO2=pool*k_ho2, NO3=pool*k_no3,
                     RO2=(ro[:, :count] @ PERMUTATION[:count])*x.RO2_cm3)
        ppb = {key: float(weights @ rate) for key, rate in terms.items()}
        total = sum(ppb.values())
        if not total > 0 or not all(np.isfinite(v) and v >= 0 for v in ppb.values()):
            raise ValueError(f"Invalid losses for {model}")
        yield dict(model=model, species=count, n=len(x), start_s=t[0], end_s=t[-1],
                   **{key+"_ppb": val for key, val in ppb.items()}, total_ppb=total,
                   shift_fraction=(ppb["H16"] + ppb["H15"]) / total,
                   H16_solver_ppb=reference,
                   H16_quadrature_error_pct=100*(ppb["H16"]/reference - 1) if reference else np.nan)


def export(root):
    folder = root / "peroxy_fates"
    rows = []
    for model in MODELS:
        x = pd.read_csv(folder / model / "timeseries.csv").query("observed == 1")
        primary = pd.read_csv(root / "study" / model / "timeseries.csv").query("observed == 1")
        np.testing.assert_array_equal(x.time_s, np.arange(30930, 53971, 60))
        common = [key for key in primary if not key.startswith("raw_")]
        np.testing.assert_allclose(x[common], primary[common], rtol=1.e-10, atol=1.e-15)
        rows.extend(losses(x, model))
    table = pd.DataFrame(rows)
    path = root / "reports" / "peroxy_fates.csv"
    path.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(path, index=False, float_format="%.12g")
    print(table[["model", "species", "shift_fraction", "H16_quadrature_error_pct"]].to_string(index=False))
    print("Wrote", path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results"))
    export(parser.parse_args().out)
