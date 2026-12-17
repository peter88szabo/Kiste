"""Reproduce the LIM2 numerical checks for the 20 July experiment."""
import argparse
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd

from kiste import ROOT, integrate, mechanism
from kiste_io import comparison, load_config, prepare


def convergence(executable, out, config, edf=None):
    """Compare the ratios and OH traces at identical experimental timestamps."""
    out.mkdir(parents=True, exist_ok=True)
    runs, contrasts = {}, []
    with tempfile.TemporaryDirectory(prefix=".convergence-", dir=out) as tmp:
        for step, tol, key in [(60, 1.e-5, "coarse"), (60, 1.e-7, "tight"),
                               (10, 1.e-5, "standard"), (2, 1.e-6, "fine")]:
            cfg = load_config(config)
            cfg["chamber"].update(forcing_step_s=step, rtol=tol, atol=tol*1000)
            setup = prepare(cfg, config.parent, edf)
            frame = integrate(mechanism("lim2"), setup, Path(tmp)/key, executable.resolve(), False)
            oh = frame.loc[frame.observed == 1, "OH_cm3"].to_numpy()
            scores = pd.DataFrame(comparison("lim2", frame, setup.observations))
            runs[key] = step, tol, oh, scores.set_index("metric").ratio
            # The small gamma5 differences must be checked as paired
            # differences, with identical forcing and tolerances on both
            # sides. The absolute numerical error of one OH trace is a
            # different quantity.
            if key in ("standard", "fine"):
                base = frame.loc[frame.observed == 1].mean()
                original = scores.set_index("metric")
                for name in ("lim2_fig3", "lim2_no_hpce"):
                    other = integrate(mechanism(name), setup, Path(tmp)/key/name,
                                      executable.resolve(), False)
                    test = other.loc[other.observed == 1].mean()
                    trial = pd.DataFrame(comparison(name, other, setup.observations)).set_index("metric")
                    for metric in [*original.index, "HPCE1_ppt", "HPCE4_ppt"]:
                        delta = (100*(trial.at[metric, "nmae"] - original.at[metric, "nmae"])
                                 if metric in original.index else np.nan)
                        contrasts.append(dict(model=name, reference="lim2", step_s=step, rtol=tol,
                                              metric=metric, baseline_mean=base[metric], trial_mean=test[metric],
                                              response_pct=100*(test[metric]/base[metric]-1) if base[metric] else np.nan,
                                              delta_nmae_pp=delta))
    rows = []
    for key, base in [("coarse", "fine"), ("standard", "fine"), ("coarse", "tight")]:
        step, tol, oh, ratio = runs[key]
        step0, tol0, oh0, ratio0 = runs[base]
        rms = 100*np.sqrt(np.mean((oh-oh0)**2))/oh0.mean()
        change = 100*(ratio/ratio0 - 1)
        print(f"{key} vs {base}: largest ratio change {change.abs().max():.6g}%, OH NRMSE {rms:.6g}%")
        for metric in ratio.index:
            rows.append(dict(model="lim2", step_s=step, rtol=tol, ref_step_s=step0, ref_rtol=tol0,
                             metric=metric, ratio=ratio[metric], ref_ratio=ratio0[metric],
                             relative_change_pct=change[metric], OH_trace_nrmse_pct=rms))
    pd.DataFrame(rows).to_csv(out/"convergence.csv", index=False)
    pd.DataFrame(contrasts).to_csv(out/"convergence_gamma5.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT/"results")
    parser.add_argument("--exe", type=Path, default=ROOT/"build/kiste")
    parser.add_argument("--edf", type=Path, help="Override the 20 July EDF path")
    args = parser.parse_args()
    convergence(args.exe, args.out, ROOT/"config/novelli.yaml", args.edf)
