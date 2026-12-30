"""Generate and validate finite alternative pFBA ensembles on the current tINIT models."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, hstack, vstack

from common import read_model, write
from inputs import archive_for, state_paths

VALIDATION_TOLERANCE = 1e-7
DISTINCT_TOLERANCE = 1e-6
NUMERICAL_CAP_SLACK = 2e-8
SEED = 20261209
L1_RELAXATIONS = (0.01, 0.05)


def model_arrays(model):
    reactions = model["reactions"]
    reaction_ids = [r["id"] for r in reactions]
    metabolite_index = {m["id"]: i for i, m in enumerate(model["metabolites"])}
    entries = [(metabolite_index[mid], j, value) for j, r in enumerate(reactions)
               for mid, value in r["metabolites"].items()]
    rows, cols, values = zip(*entries)
    stoich = csr_matrix((values, (rows, cols)), shape=(len(metabolite_index), len(reactions)))
    bounds = np.asarray([(r["lower_bound"], r["upper_bound"]) for r in reactions])
    objective = np.asarray([r.get("objective_coefficient", 0.0) for r in reactions])
    if not objective.any():
        raise ValueError(f"No primary objective in model {model.get('id')}")
    return reaction_ids, stoich, bounds, objective


def ensemble(model_path, archive_path, probes, l1_relaxation=None):
    ids, stoich, bounds, objective = model_arrays(read_model(model_path))
    n = len(ids)
    split_stoich = hstack([stoich, -stoich], format="csr")
    split_objective = np.r_[objective, -objective]
    l1 = np.ones(2 * n)
    lower, upper = bounds.T
    split_bounds = np.column_stack((np.r_[lower.clip(0), (-upper).clip(0)],
                                    np.r_[upper.clip(0), (-lower).clip(0)]))
    zeros = np.zeros(stoich.shape[0])

    def optimize(cost, constraints, rhs, *, presolve=True, l1_cap=None):
        extra = {} if l1_cap is None else {"A_ub": csr_matrix(l1), "b_ub": [l1_cap]}
        return linprog(cost, A_eq=constraints, b_eq=rhs, bounds=split_bounds, method="highs",
                       options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9,
                                "presolve": presolve, "time_limit": 15}, **extra)

    primary = optimize(-split_objective, split_stoich, zeros)
    if not primary.success:
        raise RuntimeError(f"{model_path}: primary optimization failed: {primary.message}")
    primary_optimum = -primary.fun
    primary_constraints = vstack([split_stoich, csr_matrix(split_objective)], format="csr")
    primary_rhs = np.r_[zeros, primary_optimum]
    parsimonious = optimize(l1, primary_constraints, primary_rhs)
    if not parsimonious.success:
        raise RuntimeError(f"{model_path}: pFBA failed: {parsimonious.message}")
    l1_optimum = parsimonious.fun
    if l1_relaxation is not None:
        cap = (1 + l1_relaxation) * l1_optimum
        rng = np.random.default_rng(SEED)
        vectors, audit = {}, []
        for probe in range(1, probes + 1):
            direction = rng.standard_normal(n)
            cost = np.r_[direction, -direction]
            solution = optimize(cost, primary_constraints, primary_rhs, l1_cap=cap)
            if not solution.success:
                solution = optimize(cost, primary_constraints, primary_rhs, presolve=False, l1_cap=cap)
            if not solution.success:
                raise RuntimeError(f"{model_path}: L1 +{l1_relaxation:.0%}, probe {probe}: {solution.message}")
            flux = solution.x[:n] - solution.x[n:]
            net_l1 = float(np.abs(flux).sum())
            split_l1 = float(solution.x.sum())
            residuals = dict(max_mass_balance=float(np.abs(stoich @ flux).max()),
                             max_bound_violation=float(max(0, (lower - flux).max(), (flux - upper).max())),
                             primary_error=float(abs(objective @ flux - primary_optimum)),
                             l1_cap_violation=float(max(0, split_l1 - cap, net_l1 - cap)))
            if not np.isfinite(flux).all() or max(residuals.values()) > VALIDATION_TOLERANCE:
                raise RuntimeError(f"{model_path}: L1 +{l1_relaxation:.0%}, probe {probe}: {residuals}")
            name = f"probe_{probe}"
            distinct = all(np.abs(flux - known).max() > DISTINCT_TOLERANCE for known in vectors.values())
            vectors[name] = flux
            audit.append(dict(vector=name, probe_seed=SEED, status="accepted", distinct=distinct,
                              primary_optimum=primary_optimum, l1_optimum=l1_optimum, l1_cap=cap,
                              l1_relaxation=l1_relaxation, net_l1=net_l1, split_l1=split_l1,
                              probe_objective=float(direction @ flux),
                              validation_tolerance=VALIDATION_TOLERANCE, **residuals))
        return ids, vectors, audit

    equalities = vstack([primary_constraints, csr_matrix(l1)], format="csr")
    rhs = np.r_[primary_rhs, l1_optimum]

    vectors, audit = {}, []

    def accept(name, flux, mode):
        residuals = dict(max_mass_balance=float(np.abs(stoich @ flux).max()),
                         max_bound_violation=float(max(0, (lower - flux).max(), (flux - upper).max())),
                         primary_error=float(abs(objective @ flux - primary_optimum)),
                         l1_error=float(abs(np.abs(flux).sum() - l1_optimum)))
        valid = np.isfinite(flux).all() and max(residuals.values()) <= VALIDATION_TOLERANCE
        distinct = valid and all(np.abs(flux - known).max() > DISTINCT_TOLERANCE for known in vectors.values())
        if distinct:
            vectors[name] = flux
        audit.append(dict(vector=name, mode=mode,
                          status="accepted" if distinct else "duplicate" if valid else "rejected",
                          **residuals))

    def net(solution):
        return solution.x[:n] - solution.x[n:]

    accept("pfba", net(parsimonious), "baseline")
    if not vectors:
        raise RuntimeError(f"{model_path}: baseline pFBA failed validation")
    if archive_path is not None and archive_path.is_file():
        with np.load(archive_path) as saved:
            saved_ids = pd.Index(saved["reaction_id"])
            if saved_ids.is_unique and set(saved_ids) == set(ids):
                indices = saved_ids.get_indexer(ids)
                # Screen four archived vectors spread across the saved search order.
                positions = np.unique(np.linspace(0, len(saved["flux"]) - 1, min(4, len(saved["flux"])), dtype=int))
                for i in positions:
                    accept(f"archive_{i}", saved["flux"][i, indices], "archive_revalidated")
            else:
                audit.append(dict(vector="archive", status="model_reaction_ids_differ"))

    rng = np.random.default_rng(SEED)
    for probe in range(probes):
        direction = rng.standard_normal(n)
        cost = np.r_[direction, -direction]
        solution = optimize(cost, equalities, rhs)
        mode = "exact"
        if not solution.success:
            solution = optimize(cost, equalities, rhs, presolve=False)
            mode = "exact_without_presolve"
        if not solution.success:
            solution = optimize(cost, primary_constraints, primary_rhs, presolve=False,
                                l1_cap=l1_optimum + NUMERICAL_CAP_SLACK)
            mode = "numerical_cap"
        name = f"probe_{probe + 1}"
        if solution.success:
            accept(name, net(solution), mode)
        else:
            audit.append(dict(vector=name, mode=mode, status="solver_failed", message=solution.message))
    for row in audit:
        row.update(primary_optimum=primary_optimum, l1_optimum=l1_optimum,
                   validation_tolerance=VALIDATION_TOLERANCE)
    return ids, vectors, audit


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vectors", type=Path)
    parser.add_argument("audit", type=Path)
    parser.add_argument("--probes", type=int, default=6)
    parser.add_argument("--l1-relaxation", type=float, choices=L1_RELAXATIONS)
    args = parser.parse_args()
    if args.probes < 1:
        parser.error("--probes must be at least one")
    audits, tables = [], []
    for model in state_paths():
        ids, vectors, audit = ensemble(model, archive_for(model), args.probes, args.l1_relaxation)
        print(f"{Path(model).name}: {len(vectors)} accepted vectors", flush=True)
        tables.extend(pd.DataFrame(dict(model=model, vector=name, reaction_id=ids, flux=flux))
                      for name, flux in vectors.items())
        audits.extend(dict(model=model, **row) for row in audit)
    write(pd.concat(tables, ignore_index=True), args.vectors)
    write(audits, args.audit)
