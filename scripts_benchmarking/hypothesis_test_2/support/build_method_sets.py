from pathlib import Path
"""
Test 1 (H1), step 1: sets of significant pathways per contrast, each method by its native criterion,
all on the main graph iJO1366_main (the 76 displayed pathways of scripts/main_runs.load_main).

  r-DPFA    Y_P^dev >= T_Y                       (dpfa_remodeling/<case>/pathway_scores_*.csv, column `significant`)
  |L_P|     |L_P| >= 75th percentile of |L_P| over the pathways of the contrast with a defined L_P
  ORA       DRF-Informative reactions (Reversed, Counter, Major, Minor) per pathway, one-sided
            hypergeometric test, background = active reactions of the contrast, BH FDR < 0.05
  deltaFBA  (Gerosa only) MILP solutions of methods/DeltaFBA/Simulations/Gerosa/MAT_Files/{X}vsGlucose.mat,
            our ORA on the deltaFBA simulations, a port of methods/DeltaFBA/Plotting/Gerosa/Enrichment_ORA.R -- not
            subsystems published by the deltaFBA authors (pool mean, Tukey cap, eps = median
            |delta|, one-sided Fisher test for Up and for Down reactions, BH FDR < 0.1 and odds > 1),
            with the reaction -> pathway annotation of iJO1366_main in place of the iJO1366 subsystems.
            The same code on the iJO1366 subsystems is compared with results/deltafba/ora (check).

Nothing is rerun: every method is read from existing outputs.

Run from the repository root:
    /opt/miniforge/bin/python results_benchmarking/test1/build_method_sets.py
"""
import os
import re
import sys

import numpy as np
import pandas as pd
import scipy.io as sio
from scipy import stats
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, os.getcwd())
sys.path.insert(0, "scripts")
from main_runs import load_main  # noqa: E402
from dpfa.utils.flux_utils import DRF_INFORMATIVE_CATEGORIES  # noqa: E402
from dpfa.working_values import T_Y  # noqa: E402

OUT = str(Path(__file__).resolve().parent)
CONTRASTS = {"Gerosa": ["Acetate", "Fructose", "Galactose", "Gluconate", "Glycerol", "Pyruvate", "Succinate"],
             "Ishii": ["pgi", "zwf", "rpe", "pgm", "WT_0_7"]}
L_PERCENTILE = 75
ORA_FDR = 0.05
DFBA_FDR = 0.10
MAT = "methods/DeltaFBA/Simulations/Gerosa/MAT_Files/{}vsGlucose.mat"
DFBA_ORA_OLD = "results/deltafba/ora/ORA_full_{}.csv"


def bh(p):
    return multipletests(p, method="fdr_bh")[1] if len(p) else np.array([])


def rdpfa_and_lp(case, pathways):
    comparison = os.path.basename(case["case_dir"])
    d = pd.read_csv(f"{case['base']}/dpfa_remodeling/{comparison}/pathway_scores_{case['tissue']}.csv").set_index("Pathways")
    d = d.reindex(pathways)
    y = d["Y_dev"]
    assert ((y >= T_Y) == d["significant"].eq(True)).all()
    lp = d["abs_L_P"]
    cut = np.nanpercentile(lp, L_PERCENTILE)
    return y, y >= T_Y, lp, lp >= cut, cut


def ora_drf(case, db, pathways):
    drf = pd.read_csv(f"{case['case_dir']}/supplementary/drf.csv")
    active = set(drf["reaction_id"])
    hits = set(drf.loc[drf["DRF_class"].isin(DRF_INFORMATIVE_CATEGORIES), "reaction_id"])
    return hypergeom_table(db, pathways, active, hits)


def hypergeom_table(db, pathways, universe, hits):
    rows = []
    for p in pathways:
        members = set(db.get_reactions_for_pathway_group(p, None)) & universe
        k = len(members & hits)
        pval = stats.hypergeom.sf(k - 1, len(universe), len(hits), len(members)) if members else np.nan
        rows.append(dict(Pathways=p, n_background=len(members), n_hits=k, pval=pval))
    t = pd.DataFrame(rows).set_index("Pathways")
    tested = t["pval"].notna()
    t.loc[tested, "FDR"] = bh(t.loc[tested, "pval"].values)
    return t


def deltafba_delta(cond):
    """Mean over the Gurobi solution pool of the delta flux of the irreversible reactions (as the R script)."""
    m = sio.loadmat(MAT.format(cond), squeeze_me=True, struct_as_record=False)
    irrev = m["modelIrrev"]
    rxns = [str(r) for r in irrev.rxns]
    pool = np.atleast_1d(m["sol_rep"].pool)
    delta = np.mean([np.asarray(s.xn, dtype=float)[:len(rxns)] for s in pool], axis=0)
    base = set(str(r) for r in m["model"].rxns)
    base_id = [r if r in base else re.sub(r"_(f|b)$", "", r) for r in rxns]
    assert set(base_id) <= base
    return pd.DataFrame(dict(rxn=rxns, base=base_id, subsystem=[str(s) for s in irrev.subSystems], delta=delta))


def deltafba_up_down(t):
    """Tukey cap on |delta|, eps = median |delta| of what is left; reactions above the cap are kept as non-hits."""
    a = t["delta"].abs()
    nz = a[a != 0]
    q1, q3 = np.quantile(nz, [0.25, 0.75])
    clean = a <= q3 + 1.5 * (q3 - q1)
    eps = np.quantile(a[clean & (a != 0)], 0.5)
    return clean & (t["delta"] >= eps), clean & (t["delta"] <= -eps), eps


def fisher_sets(sets, universe_size, hits):
    """One-sided Fisher test per set (dict name -> set of reaction rows); BH over the sets."""
    rows = []
    for name, members in sets.items():
        k = len(members & hits)
        table = [[k, len(hits) - k], [len(members) - k, universe_size - len(members) - len(hits) + k]]
        odds, p = stats.fisher_exact(table, alternative="greater")
        rows.append(dict(name=name, n_total=len(members), n_hits=k, pval=p, odds=odds))
    t = pd.DataFrame(rows).set_index("name")
    t["FDR"] = bh(t["pval"].values)
    return t


def deltafba(cond, db, pathways):
    t = deltafba_delta(cond)
    up, down, eps = deltafba_up_down(t)
    kegg = {p: set(t.index[t["base"].isin(set(db.get_reactions_for_pathway_group(p, None)))]) for p in pathways}
    native = {s: set(g.index) for s, g in t.groupby("subsystem")}
    out = {}
    for label, sets in (("kegg", kegg), ("native", native)):
        res = {reg: fisher_sets(sets, len(t), set(t.index[mask])) for reg, mask in (("Up", up), ("Down", down))}
        sig = {reg: (r["FDR"] < DFBA_FDR) & (r["odds"] > 1) for reg, r in res.items()}
        out[label] = pd.DataFrame(dict(pval_up=res["Up"]["pval"], pval_down=res["Down"]["pval"],
                                       FDR_up=res["Up"]["FDR"], FDR_down=res["Down"]["FDR"], n_total=res["Up"]["n_total"],
                                       n_up=res["Up"]["n_hits"], n_down=res["Down"]["n_hits"],
                                       significant=sig["Up"] | sig["Down"]))
    return out["kegg"], out["native"], eps


def check_native(cond, native):
    """Compare the iJO1366-subsystem version with the R output on disk (ORA_full_<cond>.csv)."""
    path = DFBA_ORA_OLD.format(cond)
    if not os.path.exists(path):
        return dict(contrast=cond, r_file="none")
    old = pd.read_csv(path)
    sig_old = set(old.loc[(old["FDR"] < DFBA_FDR) & (old["Odds"] > 1), "Subsystems"])
    sig_new = set(native.index[native["significant"]])
    up = old[old["Reg"] == "Up-reactions"].set_index("Subsystems")["pval"]
    return dict(contrast=cond, r_file=os.path.basename(path), eps_r=old["eps"].iloc[0], n_sig_r=len(sig_old),
                n_sig_python=len(sig_new), n_common=len(sig_old & sig_new),
                only_r="; ".join(sorted(sig_old - sig_new)), only_python="; ".join(sorted(sig_new - sig_old)),
                n_subsystems_r=len(up))


def main():
    os.makedirs(OUT, exist_ok=True)
    db, pathways, cases = load_main()
    long, sizes, checks = [], [], []
    for ds, contrasts in CONTRASTS.items():
        for c in contrasts:
            case = cases[(ds, c)]
            y, y_sig, lp, lp_sig, cut = rdpfa_and_lp(case, pathways)
            ora = ora_drf(case, db, pathways)
            methods = {"r-DPFA": (y, y_sig), "|L_P|": (lp, lp_sig), "ORA": (ora["FDR"], ora["FDR"] < ORA_FDR)}
            row = dict(dataset=ds, contrast=c, n_pathways=len(pathways), n_with_active=int(y.notna().sum()),
                       L_P_cut=cut, ora_n_informative=int(ora["n_hits"].sum()))
            if ds == "Gerosa":
                kegg, native, eps = deltafba(c, db, pathways)
                methods["deltaFBA"] = (kegg[["FDR_up", "FDR_down"]].min(axis=1), kegg["significant"])
                kegg.assign(contrast=c).to_csv(f"{OUT}/deltafba_kegg_{c}.csv")
                checks.append(dict(check_native(c, native), eps_python=eps))
            for m, (score, sig) in methods.items():
                long.append(pd.DataFrame(dict(dataset=ds, contrast=c, method=m, Pathways=pathways, score=score.values,
                                              significant=np.asarray(sig, dtype=bool))))
                row[m] = int(np.sum(sig))
            sizes.append(row)
            ora.assign(dataset=ds, contrast=c).to_csv(f"{OUT}/ora_drf_{ds}_{c}.csv")
    pd.concat(long).to_csv(f"{OUT}/method_sets.csv", index=False)
    sizes = pd.DataFrame(sizes)
    sizes.to_csv(f"{OUT}/set_sizes.csv", index=False)
    pd.DataFrame(checks).to_csv(f"{OUT}/deltafba_native_check.csv", index=False)
    pd.set_option("display.width", 250)
    print(sizes.to_string(index=False))
    print(pd.DataFrame(checks).to_string(index=False))


if __name__ == "__main__":
    main()
