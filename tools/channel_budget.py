"""Trace selected OH/CO production paths and the GC response in archived runs.

Only sample-grid integrals are used here. The full primary shift and product
integrals from the solver are checked independently by tools.verify_campaign.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def interval_sum(t, rate):
    """Trapezoid integral of a rate on a strictly increasing time grid."""
    t, rate = np.asarray(t), np.asarray(rate)
    if t.ndim != 1 or len(t) < 2 or rate.shape != t.shape or not (np.diff(t) > 0).all():
        raise ValueError("Check times and rates")
    return .5 * (np.diff(t) @ (rate[:-1] + rate[1:]))


def diagnostics(x, obs):
    """x contains only the observed rows. Gross sources are ppbv equivalents."""
    np.testing.assert_array_equal(x.time_s.to_numpy(), obs.time_s.to_numpy())
    t = x.time_s
    unit = 1.e9 / x.air_cm3
    gc = obs.M_MVK_MACR_GCFID.notna().to_numpy()
    if not gc.any():
        raise ValueError("No GC samples for the product sum")
    fields = ("MVK_ppb", "MACR_ppb", "ISOPOOH_ppb")
    np.testing.assert_allclose(x[list(fields)].sum(axis=1), x.PRODUCT_ppb, rtol=2.e-11)
    row = {f"GC_{name}": float(x.loc[gc, name].mean()) for name in (*fields, "PRODUCT_ppb")}
    row.update(n_gc=int(gc.sum()), n_rows=len(t), start_s=t.iloc[0], end_s=t.iloc[-1])
    # Reactions 1614–1615 and 1638–1639 each split 50:50, producing one
    # or two OH radicals. Case II produces two or one CO respectively.
    for site, index in [("C1", 1), ("C4", 4)]:
        def integrate(v):
            return interval_sum(t, v)
        photo = integrate(x[f"JHPALD_{site}_s"] * x[f"HPALD{index}_ppb"])
        dhp = integrate(unit * x[f"kDHP_{site}_s"] * x[f"diHPCARP{index}_cm3"])
        epoxy = integrate(unit * x[f"F_HPCE_{site}"])
        row[f"OH_photo_{site}"] = 1.5 * photo
        row[f"CO_photo_{site}"] = (1.0 if site == "C1" else 1.5) * photo
        # 1906 and 1911 each form one CO and one OH. Reactions 1951–1952
        # each form one OH, with no CO in the current epoxide channel.
        row[f"OH_DHP_{site}"] = dhp
        row[f"OH_HPCE_{site}"] = epoxy
        for key in ("F16", "F_HPCE"):
            sol = x[f"cum_{key}_{site}_ppb"]
            grid = integrate(unit * x[f"{key}_{site}"])
            row[f"grid_{key}_{site}"] = grid
            row[f"solver_{key}_{site}"] = sol.iloc[-1] - sol.iloc[0]
    for kind in ("OH_photo", "CO_photo", "OH_DHP", "OH_HPCE"):
        row[kind] = row[kind+"_C1"] + row[kind+"_C4"]
    row["OH_selected"] = row["OH_photo"] + row["OH_DHP"] + row["OH_HPCE"]
    row["CO_selected"] = row["CO_photo"] + row["OH_DHP"]
    # Independent recycling diagnostic. NO is already in ppbv, and HO2
    # is the chemical concentration, before the LIF interference operator.
    row["OH_HO2_NO"] = interval_sum(t, 3.45e-12*np.exp(270/x.T_K)*x.NO_ppb*x.HO2_cm3)
    if not np.isfinite(list(row.values())).all():
        raise ValueError("Non-finite channel integral")
    return row


def export(root):
    root = Path(root)
    rows = []
    for run in ("study", "logged", "day18", "day19"):
        folder = root/run
        obs = pd.read_csv(folder/"observations.csv")
        scores = pd.read_csv(folder/"scores.csv").query('metric == "PRODUCT_ppb"').set_index("model")
        for model in json.loads((folder/"manifest.json").read_text())["models"]:
            x = pd.read_csv(folder/model/"timeseries.csv").query("observed == 1")
            row = diagnostics(x, obs)
            np.testing.assert_allclose(row["GC_PRODUCT_ppb"], scores.at[model, "model_mean"], rtol=2.e-11)
            rows.append(dict(run=run, model=model, **row))
    out = root/"reports/channel_budget.csv"
    pd.DataFrame(rows).to_csv(out, float_format="%.13g", index=False)
    print(f"Checked GC signals and exported {len(rows)} production budgets to {out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results"))
    export(parser.parse_args().out)
