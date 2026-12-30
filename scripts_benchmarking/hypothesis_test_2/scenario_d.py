"""Run Scenario D and test feasibility with all exchanges fixed."""
from pathlib import Path

import cobra
import numpy as np
import pandas as pd
from cobra.exceptions import Infeasible
from cobra.util.array import create_stoichiometric_matrix

from analyze import (
    ATPM, BIOMASS, GENOME, KS, OUT, SAVE_FLOOR, Runs, Scenario, build,
    final_methods, measured, solve_fluxes,
)
from drf_v1_ora import HIT_CATEGORIES, ORA_FDR, classify, hypergeom_table
from tf_common import pathway_ids

THRESHOLDS = (0.25, 0.50, 0.75)
TARGETS = {"map00030", "map00010"}


def check_solution(model, fluxes):
    ordered = fluxes.loc[[r.id for r in model.reactions]].to_numpy()
    residual = float(np.abs(create_stoichiometric_matrix(model, array_type="dok") @ ordered).max())
    bound_violation = max(
        0.0, max(max(r.lower_bound - v, v - r.upper_bound)
                 for r, v in zip(model.reactions, ordered))
    )
    tolerance = model.solver.configuration.tolerances.feasibility
    if not np.isfinite(ordered).all() or max(residual, bound_violation) > tolerance:
        raise ValueError(f"Flux balance residual {residual}, bound violation {bound_violation}, tolerance {tolerance}")
    return dict(max_abs_Sv=residual, max_bound_violation=bound_violation, solver_tolerance=tolerance)


def score_pathways(runs, members, key, ctrl, exp):
    # Score the exported flux representation used by the other Test 2 scenarios.
    ctrl = ctrl.where(ctrl.abs() >= SAVE_FLOOR, 0.0)
    exp = exp.where(exp.abs() >= SAVE_FLOOR, 0.0)
    scenario = Scenario(ctrl, exp)
    pathways, methods, _, _ = final_methods.contrast(scenario, "scenario", members, key)
    y, _, _ = methods["r-DPFA"]
    scores = [pd.DataFrame(dict(method="r-DPFA", threshold=1.0, Y_dev=y,
                                rank=y.rank(method="min", ascending=False),
                                selected=y.ge(1.0)))]
    active = set(scenario.table.reaction_id)
    for threshold in THRESHOLDS:
        categories = classify(ctrl, exp, threshold)
        hits = set(categories.index[categories.isin(HIT_CATEGORIES)])
        if not hits <= active:
            raise ValueError("Legacy hits include reactions outside the active ORA background")
        ora = hypergeom_table(runs.db, pathways, active, hits).rename(columns={"pval": "p", "FDR": "q"})
        scores.append(ora.assign(method="DPFA v1 + ORA", threshold=threshold,
                                 rank=ora.p.rank(method="min"),
                                 selected=ora.q.lt(ORA_FDR) & ora.n_hits.gt(0)))
    for table in scores:
        table.index = table.index.rename("Pathways")
        table["pathway_id"] = table.index.map(key).str.replace(r"^KP_", "map", regex=True)
        table["n_selected_pathways"] = int(table.selected.sum())
        table["n_ranked_pathways"] = int(table["rank"].notna().sum())
    return pd.concat(scores).reset_index()


def main(out):
    genome = cobra.io.load_json_model(GENOME)
    meas = measured()
    base = build(genome, meas, 1.0, "exact")
    ctrl = solve_fluxes(base)
    check_solution(base, ctrl)
    if ctrl.PGI <= 0:
        raise ValueError("Scenario D requires positive control PGI flux")

    runs = Runs()
    members = {p: runs.members(p) for p in runs.pathways}
    key = pathway_ids().__getitem__
    diagnostics, scores = [], []
    fluxes = {"control (k = 1)": ctrl}
    for k in KS:
        model = build(genome, meas, k, "exact")
        cap = 0.2 * k * ctrl.PGI
        for fixed in (True, False):
            with model:
                if fixed:
                    for rid in [r.id for r in model.exchanges] + [BIOMASS, ATPM]:
                        v = k * ctrl[rid]
                        model.reactions.get_by_id(rid).bounds = (v, v)
                check_solution(model, k * ctrl)
                model.reactions.PGI.upper_bound = cap
                row = dict(k=k, exchange_constraints="all fixed" if fixed else "Scenario A",
                           PGI_scaled_control=k * ctrl.PGI, PGI_upper_bound=cap,
                           G6PDH2r_scaled_control=k * ctrl.G6PDH2r)
                try:
                    exp = solve_fluxes(model)
                except Infeasible:
                    diagnostics.append(dict(**row, status="infeasible"))
                    continue

                checks = check_solution(model, exp)
                diagnostics.append(dict(**row, status="optimal", **checks, PGI_flux=exp.PGI,
                                        G6PDH2r_flux=exp.G6PDH2r, growth_flux=exp[BIOMASS],
                                        ATPM_flux=exp[ATPM]))
                scores.append(score_pathways(runs, members, key, ctrl, exp).assign(
                    k=k, exchange_constraints=row["exchange_constraints"]))
                fluxes[f"k = {k}, {row['exchange_constraints']}"] = exp

    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(diagnostics).to_csv(out / "scenario_d_feasibility.csv", index=False)
    pd.DataFrame(fluxes).rename_axis("reaction_id").to_csv(out / "scenario_d_fluxes.csv")
    if not scores:
        raise RuntimeError("Scenario D has no feasible pFBA solutions")
    all_scores = pd.concat(scores, ignore_index=True)
    targets = all_scores[all_scores.pathway_id.isin(TARGETS)]
    if len(targets) != 2 * (1 + len(THRESHOLDS)) * len(scores):
        raise ValueError("Both target maps must be present for each scenario and method")
    all_scores.to_csv(out / "scenario_d_pathway_scores.csv", index=False)
    targets.to_csv(out / "scenario_d_targets.csv", index=False)


if __name__ == "__main__":
    main(Path(OUT))
