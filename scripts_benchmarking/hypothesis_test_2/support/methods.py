"""
Final Test 1, methods: every method by its own criterion, on the KEGG graph iJO1366_main (main) and on the
native subsystems of iJO1366 (sensitivity), from the saved pFBA fluxes and DRF tables of the main runs.

  r-DPFA     Y_dev = sum of u_r over the pathway's reactions, called when Y_dev >= T_Y = 1.0
             Y_own = the part from reactions that lie in this pathway only (among the pathways of the graph),
             Y_shared = Y_dev - Y_own; descriptive columns, not a filter
  |L_P|      |log2 of the total-flux ratio| over the pathway's active reactions, called when >= 75th percentile
             over the pathways with a defined L_P
  ORA        hits = reactions of the informative DRF classes (Reversed, Counter, Major, Minor; column DRF_class,
             no direction), one-sided hypergeometric test, background = active reactions of the contrast,
             BH over the pathways with an active reaction, FDR < 0.05.  CORRECTED version (test1/ counted
             Reversed only).
  flux size  top n by F_ctrl = sum |v_ctrl| over the pathway's reactions, n = number of r-DPFA calls
  deltaFBA   Gerosa only: the port of Enrichment_ORA.R (test1/build_method_sets.deltafba)

Outputs:
  scores.csv         graph x contrast x method x pathway: score, rank, n_ranked, significant
  rdpfa_tables.csv   graph x contrast x pathway: Y_dev, Y_own, Y_shared, class counts (incl. On / Off), F_ctrl
  contributions.csv  graph x contrast x pathway x informative reaction: class, u_r, number of pathways of the reaction
  set_sizes.csv      number of called pathways per graph, contrast and method
  check_against_production.csv  r-DPFA on KEGG against the pathway score tables of the DPFA runs

Pathways scored (since 2026-10-29): per contrast and graph, those with >= 3 reactions present in the two context
models (Runs.universe, the set DPFA ranks since its fix of 2026-10-23); check_against_production.csv compares Y_dev
on KEGG with the pathway score tables of the DPFA runs.

Run from the repository root:
    /opt/miniforge/bin/python results_benchmarking/test1_final/methods.py
"""
import numpy as np
import pandas as pd
from scipy import stats

from tf_common import (CLASSES, DATASET_OF, EPSILON, INFORMATIVE, L_PERCENTILE, ORA_FDR, OUT, T_Y, Runs, graphs)
from build_method_sets import bh, deltafba  # noqa: E402  (test1)


def contrast(runs, c, members, key):
    P = runs.universe(c, members)
    drf = runs.drf(c).set_index("reaction_id")
    ctrl, _ = runs.fluxes(c)
    active = set(drf.index)
    mult = pd.Series([r for p in P for r in members[p]]).value_counts()
    rows = {p: drf[drf.index.isin(members[p])].sort_index() for p in P}
    scored = [p for p in P if len(rows[p])]
    y = pd.Series({p: round(float(rows[p]["u_r"].sum()), 9) for p in scored}).reindex(P)
    y_own = pd.Series({p: round(float(rows[p].loc[mult.reindex(rows[p].index).values == 1, "u_r"].sum()), 9) for p in scored}).reindex(P)
    t_b = pd.Series({p: rows[p]["flux_control"].abs().sum() for p in scored})
    t_a = pd.Series({p: rows[p]["flux_experimental"].abs().sum() for p in scored})
    lp = np.log2(t_a.clip(lower=EPSILON) / t_b).where(t_b >= EPSILON).abs().reindex(P)
    hits = set(drf.index[drf["DRF_class"].isin(INFORMATIVE)])
    pval = pd.Series({p: stats.hypergeom.sf(len(members[p] & hits) - 1, len(active), len(hits), len(members[p] & active))
                      for p in scored}).reindex(P)
    fdr = pd.Series(bh(pval.dropna().values), index=pval.dropna().index).reindex(P)
    f_ctrl = pd.Series({p: ctrl.reindex(sorted(members[p])).abs().sum() for p in P})
    y_sig = (y >= T_Y - 1e-9).fillna(False)
    base = pd.Series(False, index=P)
    base[sorted(P, key=lambda p: (-f_ctrl[p], key(p)))[:int(y_sig.sum())]] = True
    methods = {"r-DPFA": (y, False, y_sig), "|L_P|": (lp, False, lp >= np.nanpercentile(lp, L_PERCENTILE)),
               "ORA": (pval, True, fdr < ORA_FDR), "flux size": (f_ctrl, False, base)}
    table = pd.DataFrame(dict(Pathways=P, n_reactions=[len(members[p]) for p in P], scored=[p in scored for p in P],
                              Y_dev=y.values, Y_own=y_own.values, Y_shared=(y - y_own).round(9).values,
                              n_active=[len(rows[p]) for p in P], F_ctrl=f_ctrl.values, abs_L_P=lp.values,
                              ora_n_hits=[len(members[p] & hits) for p in P], ora_p=pval.values, ora_FDR=fdr.values))
    for k in CLASSES:
        table[f"n_{k.lower()}"] = [int((rows[p]["DRF_class"] == k).sum()) for p in P]
    contrib = pd.DataFrame([(p, r, x.DRF_class, x.u_r, int(mult[r]), x.flux_control, x.flux_experimental)
                            for p in P for r, x in rows[p][rows[p]["u_r"] > 0].iterrows()],
                           columns=["Pathways", "reaction", "DRF_class", "u_r", "n_pathways", "flux_control", "flux_experimental"])
    return P, methods, table, contrib


def check_against_production(runs, kegg):
    """r-DPFA on KEGG against the pathway score tables of the DPFA runs: same pathway set, Y_dev, significance."""
    rows = []
    for c in DATASET_OF:
        case = runs.cases[c]
        prod = runs.scores(c)
        mine = kegg[(kegg["contrast"] == c) & (kegg["method"] == "r-DPFA")].set_index("Pathways")
        both = mine.index.intersection(prod.index)
        y = mine.loc[both, "score"].fillna(0.0)
        rows.append(dict(contrast=c, n_pathways_here=len(mine), n_pathways_production=len(prod),
                         only_here="; ".join(sorted(set(mine.index) - set(prod.index))),
                         only_production="; ".join(sorted(set(prod.index) - set(mine.index))),
                         max_abs_dY=float((y - prod.loc[both, "Y_dev"]).abs().max()),
                         n_significant_differs=int((mine.loc[both, "significant"] != prod.loc[both, "significant"].astype(bool)).sum()),
                         run=case["case_dir"]))
    return pd.DataFrame(rows)


def main():
    runs = Runs()
    long, tables, contribs = [], [], []
    for graph, (members, key, central) in graphs(runs).items():
        for c, ds in DATASET_OF.items():
            P, methods, table, contrib = contrast(runs, c, members, key)
            if ds == "Gerosa":
                kegg, nat, _ = deltafba(c, runs.db, runs.pathways)
                d = (kegg if graph == "KEGG" else nat).reindex(P)
                assert d["n_total"].notna().all()
                methods["deltaFBA"] = (d[["pval_up", "pval_down"]].min(axis=1), True, d["significant"])
            for m, (score, asc, sig) in methods.items():
                score = score.reindex(P)
                long.append(pd.DataFrame(dict(graph=graph, dataset=ds, contrast=c, method=m, Pathways=P, score=score.values,
                                              rank=score.rank(method="min", ascending=asc).values,
                                              n_ranked=int(score.notna().sum()),
                                              significant=sig.reindex(P).fillna(False).astype(bool).values)))
            table.insert(0, "contrast", c), table.insert(0, "dataset", ds), table.insert(0, "graph", graph)
            table["central"] = table["Pathways"].isin(central)
            table["called"] = methods["r-DPFA"][2].reindex(P).values
            tables.append(table)
            contribs.append(contrib.assign(graph=graph, contrast=c))
    long, tables, contribs = (pd.concat(x, ignore_index=True) for x in (long, tables, contribs))
    long.to_csv(f"{OUT}/scores.csv", index=False)
    tables.to_csv(f"{OUT}/rdpfa_tables.csv", index=False)
    contribs[["graph", "contrast", "Pathways", "reaction", "DRF_class", "u_r", "n_pathways", "flux_control", "flux_experimental"]].to_csv(
        f"{OUT}/contributions.csv", index=False)
    sizes = long[long["significant"]].groupby(["graph", "dataset", "contrast", "method"], sort=False).size().unstack(fill_value=0).reset_index()
    sizes.to_csv(f"{OUT}/set_sizes.csv", index=False)

    check = check_against_production(runs, long[long["graph"] == "KEGG"])
    check.to_csv(f"{OUT}/check_against_production.csv", index=False)
    pd.set_option("display.width", 250)
    print(check.to_string(index=False))
    print(sizes.to_string(index=False))


if __name__ == "__main__":
    main()
