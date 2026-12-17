"""Independent reaction accounting for modelled OH and the GC product signal.

The Fortran replay reports all 1,959 reaction rates at the original 385 row
times. Gross formation and destruction count repeated species on both sides.
They are compared with the KPP chemical derivative before any aggregation.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from shutil import copyfile
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from tools.prepare_mechanism import ROOT, ISOPOOH, RXN

NAMES = ("mcm", "novelli_mcm", "m0", "m1", "m2", "m3", "caltech", "tier2_branching",
         "lim1", "lim2_rcc", "lim2")
SPECIES = ("OH", "HO2", "MACR", "MVK", "CO", "C5H8", "ISOPOOH")
GC = {"MACR":"MACR_ppb", "MVK":"MVK_ppb", "ISOPOOH":"ISOPOOH_ppb"}
OH_SOURCES = {"water":(13,), "HONO":(42,), "NO_HO2":(24,), "beta":(1582,1583),
              "HPALD":(1614,1615,1638,1639), "DHP":(1906,1911), "HPCE":(1951,1952)}
REACTIONS = 1959


def stoichiometry():
    """Each column is a reaction. Each row gives multiplicities for one species."""
    sides = np.zeros((2, len(SPECIES), REACTIONS), dtype=int)
    indices = set()
    for path in ["mcm_latest_export.eqn", "kiste.eqn"]:
        for line in (ROOT/"model"/path).read_text().splitlines():
            match = RXN.fullmatch(line)
            if not match:
                continue
            j = int(match[1])-1
            if j in indices or j not in range(REACTIONS):
                raise ValueError(f"Unexpected reaction {j+1}")
            indices.add(j)
            for s in (0, 1):
                for name in match[2+s].split(" + "):
                    if name in ISOPOOH:
                        name = "ISOPOOH"
                    if name in SPECIES:
                        sides[s,SPECIES.index(name),j] += 1
    if len(indices) != REACTIONS:
        raise ValueError("Check missing reaction labels")
    return sides


def checked_rates(data, t, sides):
    """Check all seven kinetic balances, allowing for cancellation near steady state."""
    matrix = data.reshape(len(t), 1+len(SPECIES)+REACTIONS)
    np.testing.assert_array_equal(matrix[:,0], t)
    rates = matrix[:,1+len(SPECIES):]
    if not np.isfinite(matrix).all() or (rates < 0.).any():
        raise ValueError("Non-finite or negative reaction rates")
    loss, source = (rates @ side.T for side in sides)
    net = matrix[:,1:1+len(SPECIES)]
    if (abs(source-loss-net) > 2.e-12*(source+loss+1.)).any():
        raise ValueError("Reaction accounting disagrees with KPP derivatives")
    return rates, source, loss, net


def at_samples(t, rate, valid):
    """Average of the running trapezoid integral at instrument sample times."""
    t, rate, valid = np.asarray(t), np.asarray(rate), np.asarray(valid)
    if rate.shape != t.shape or valid.shape != t.shape or not valid.any() or not (np.diff(t)>0.).all():
        raise ValueError("Sample integral needs valid ordered rows")
    steps = .5*np.diff(t)*(rate[:-1]+rate[1:])
    return np.r_[0.,np.cumsum(steps)][valid].mean()


def summarize(data, x, obs, sides):
    t = x.time_s.to_numpy()
    np.testing.assert_array_equal(t, obs.time_s)
    rates, source, loss, net = checked_rates(data, t, sides)
    oh = obs.OH_LIF.notna().to_numpy()
    gc = obs.M_MVK_MACR_GCFID.notna().to_numpy()
    # Check gross chemical loss against the diagnostic excluding ISOPOOH.
    with_iso = (sides[0,0]*sides[0,-1]).astype(bool)
    np.testing.assert_allclose(loss[:,0]-rates[:,with_iso].sum(axis=1), x.kOH_s*x.OH_cm3,
                               rtol=2.e-11, atol=1.e-10)
    oh_source = rates*sides[1,0]
    means = oh_source[oh].mean(axis=0)/1.e6
    row = dict(n_OH=int(oh.sum()), n_GC=int(gc.sum()), mean_OH=x.OH_cm3[oh].mean()/1.e6,
               P=source[oh,0].mean()/1.e6, L=loss[oh,0].mean()/1.e6, D=net[oh,0].mean()/1.e6)
    row["k_loss_s"] = row["L"]/row["mean_OH"]
    for key, ids in OH_SOURCES.items():
        row["P_"+key] = means[np.array(ids)-1].sum()
    row["P_other"] = row["P"] - sum(row["P_"+key] for key in OH_SOURCES)
    for name, ids in [("isoprene",sides[0,SPECIES.index("C5H8")].astype(bool)), ("ISOPOOH",with_iso)]:
        row["k_"+name+"_s"] = (rates[:,ids & (sides[0,0]>0)].sum(axis=1)[oh].mean()
                               / (1.e6*row["mean_OH"]))
    row["k_other_s"] = row["k_loss_s"] - row["k_isoprene_s"] - row["k_ISOPOOH_s"]

    def gc_term(r):
        return at_samples(t, r * 1.e9 / x.air_cm3, gc)

    # Accumulate from the first observed time, retaining the already formed
    # inventory. Density changes preserve mixing ratios. These species have
    # no external feeds. Dilution applies to each of the three inventories.
    for species, label in GC.items():
        i = SPECIES.index(species)
        row[species+"_initial"] = x[label].iloc[0]
        row[species+"_GC"] = x[label][gc].mean()
        row[species+"_source"] = gc_term(source[:,i])
        row[species+"_loss"] = gc_term(loss[:,i])
        row[species+"_dilution"] = at_samples(t, x[label]*obs.DILUTION.to_numpy(), gc)
        row[species+"_residual"] = (row[species+"_GC"]-row[species+"_initial"]-row[species+"_source"]
                                    +row[species+"_loss"]+row[species+"_dilution"])
    for name, idx in [("MACR_alkoxy",431), ("MACR_beta",1583), ("MVK_alkoxy",344), ("MVK_beta",1582),
                      ("alkoxy_II_NO",429), ("alkoxy_I_NO",342)]:
        row[name] = gc_term(rates[:,idx-1])
    for name, idx in [("MACR",[965,966,967]), ("MVK",[355,356])]:
        row[name+"_other"] = row[name+"_source"]-row[name+"_beta"]-row[name+"_alkoxy"]
        row[name+"_OH_loss"] = gc_term(rates[:,np.array(idx)-1].sum(axis=1))
    return row


def replay(exe, folder, model, obs, sides):
    with TemporaryDirectory() as work:
        tmp = Path(work)
        for name in ("experiment.nml","model.nml","events.dat","forcing.dat"):
            copyfile(folder/model/name,tmp/name)
        result = run([exe], cwd=tmp, capture_output=True, text=True)
        if result.returncode:
            raise RuntimeError(f"Reaction replay failed for {folder.name}/{model}\n{result.stdout}\n{result.stderr}")
        x = pd.read_csv(folder/model/"timeseries.csv").query("observed==1")
        keys = [k for k in x if not k.startswith("raw_")]
        replayed = pd.read_csv(tmp/"state.csv",usecols=keys).query("observed==1")
        np.testing.assert_allclose(x[keys],replayed[keys],rtol=1.e-10,atol=1.e-15)
        record = summarize(np.fromfile(tmp/"reactions.bin",dtype=np.float64),x,obs,sides)
        return dict(run=folder.name,model=model,**record)


def difference(target, reference):
    """Exact midpoint split of change in paired mean OH = (P - D)/k."""
    k = .5*(target.k_loss_s + reference.k_loss_s)
    oh = .5*(target.mean_OH + reference.mean_OH)
    diff = target-reference
    result = {key: diff[key]/k for key in [*("P_"+g for g in OH_SOURCES), "P_other"]}
    result["derivative"] = -diff.D/k
    for name in ["isoprene","ISOPOOH","other"]:
        result["loss_"+name] = -oh * diff["k_"+name+"_s"]/k
    np.testing.assert_allclose(sum(result.values()), diff.mean_OH, atol=1.e-10)
    return dict(total=diff.mean_OH, **result)


def verify(root):
    """Reconstruct the archived balances without the raw EDF or solver."""
    data = pd.read_csv(root/"reports/reaction_budget.csv").set_index(["run","model"]).sort_index()
    changes = pd.read_csv(root/"reports/oh_difference.csv").set_index(["run","target","reference"]).sort_index()
    scores = pd.read_csv(root/"reports/all_scores.csv").set_index(["run","model","metric"]).sort_index()
    channels = pd.read_csv(root/"reports/channel_budget.csv").set_index(["run","model"]).sort_index()
    keys = pd.MultiIndex.from_product([["study","logged"],NAMES], names=data.index.names)
    pd.testing.assert_index_equal(data.index, keys.sort_values())
    if len(changes)!=40 or not np.isfinite(data.to_numpy()).all() or not np.isfinite(changes.to_numpy()).all():
        raise ValueError("Incomplete OH and GC budgets")
    np.testing.assert_allclose(data.P, data.filter(regex="^P_").sum(axis=1), rtol=2.e-12)
    np.testing.assert_allclose(data.P-data.L, data.D, atol=1.e-10)
    np.testing.assert_allclose(data.L/data.mean_OH, data.k_loss_s, rtol=2.e-12)
    for species, label in GC.items():
        np.testing.assert_allclose(data[species+"_GC"],channels.loc[data.index,"GC_"+label],rtol=2.e-11)
        residual = data[species+"_residual"]
        if residual.abs().max() > .001:
            raise ValueError(f"Check integration of {species} at the GC samples")
        np.testing.assert_allclose(data[species+"_GC"],data[species+"_initial"]+data[species+"_source"]
                                   -data[species+"_loss"]-data[species+"_dilution"]+residual, rtol=2.e-12)
    for run_name, model in keys:
        rec = data.loc[run_name,model]
        matched = scores.loc[run_name,model,"OH_cm3"]
        np.testing.assert_allclose(rec.mean_OH,matched.model_mean/1.e6)
        if rec.n_OH!=matched.n or rec.n_GC!=scores.loc[run_name,model,"PRODUCT_ppb"].n:
            raise ValueError("Inconsistent sample counts")
        for target in ("lim2","lim2_rcc"):
            if target == model:
                continue
            expected = difference(data.loc[run_name,target],rec)
            np.testing.assert_allclose(changes.loc[run_name,target,model][list(expected)],
                                       list(expected.values()),atol=1.e-10)
    return data,changes


def export(root, exe, jobs):
    sides = stoichiometry()
    rows, changes = [], []
    for folder in (root/"study",root/"logged"):
        obs = pd.read_csv(folder/"observations.csv")
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            for row in pool.map(lambda m: replay(exe,folder,m,obs,sides),NAMES):
                print(folder.name,row["model"],"checked all chemical balances",flush=True)
                rows.append(row)
    data = pd.DataFrame(rows).set_index(["run","model"])
    for selector in ("study","logged"):
        for target in ("lim2","lim2_rcc"):
            for name in NAMES:
                if target != name:
                    changes.append(dict(run=selector,target=target,reference=name,
                                        **difference(data.loc[selector,target], data.loc[selector,name])))
    for name, table in [("reaction_budget",data.reset_index()),("oh_difference",pd.DataFrame(changes))]:
        table.to_csv(root/"reports"/(name+".csv"),index=False,float_format="%.14g")
    verify(root)
    print("Maximum GC quadrature residuals, ppbv")
    print(data.filter(regex="_residual$").abs().max())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=ROOT/"results")
    parser.add_argument("--exe",type=Path,default=ROOT/"build/reaction_budget")
    parser.add_argument("--jobs",type=int,default=2)
    args = parser.parse_args()
    export(args.out,args.exe.resolve(),args.jobs)
