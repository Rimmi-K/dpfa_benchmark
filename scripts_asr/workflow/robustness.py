"""Recompute DRF, pathway ranks and Scheme C on the same joint pFBA pairs."""
import argparse
from itertools import product
from pathlib import Path
from inputs import TEST_DIR

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
import yaml

from dpfa.utils.flux_utils import EPSILON_DEFAULT
from dpfa.utils.turnover import scc_adj_from_turnover
from common import (
    DEFAULT_SCC_EFFECT, TAU_F, T_Y, adaptive_drf, baseline_drf, compare_scores, compare_sets,
    metabolite_sets, membership_matrix, pathway_map, read,
    read_model, structural_membership, write,
)

from inputs import case_files, cases, state_paths
from optima import L1_RELAXATIONS


def turnover_matrix(model, reaction_ids, pairs, annotation):
    indices = {rid: i for i, rid in enumerate(reaction_ids)}
    positions = {key: i for i, key in enumerate(pairs)}
    entries = [(positions[(mid, path)], indices[r["id"]], abs(coefficient))
               for r in model["reactions"] for path in annotation.get(r["id"], ())
               for mid, coefficient in r["metabolites"].items() if (mid, path) in positions]
    rows, cols, values = zip(*entries) if entries else ([], [], [])
    return csr_matrix((values, (rows, cols)), shape=(len(pairs), len(reaction_ids)))


def metabolite_inputs(case, annotation, reactions, states, structure):
    pairs = list(zip(structure.metabolite_id, structure["Pathway Group"]))
    indices = {rid: i for i, rid in enumerate(reactions)}
    degrees = {}
    for model_key in ("control_model", "experimental_model"):
        for reaction in read_model(case[model_key])["reactions"]:
            for mid in reaction["metabolites"]:
                degrees.setdefault(mid, set()).add(reaction["id"])
    positions = [(i, indices[rid]) for i, rxns in enumerate(structure.Reactions) for rid in rxns.split(";")]
    rows, cols = zip(*positions) if positions else ([], [])
    memberships = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(pairs), len(reactions)))
    degree = np.array([len(degrees[mid]) for mid, _ in pairs])

    turnovers = []
    for model_key, vectors in zip(("control_model", "experimental_model"), states):
        model = read_model(case[model_key])
        matrix = turnover_matrix(model, reactions, pairs, annotation)
        turnovers.append({name: dict(zip(pairs, matrix @ np.abs(flux))) for name, flux in vectors.items()})
    return memberships, degree, turnovers


def read_ensemble(path):
    frame = read(path)
    return {model: {name: table.set_index("reaction_id").flux for name, table in state.groupby("vector")}
            for model, state in frame.groupby("model")}


def paired_contrast(case, ensembles, annotation, *, frozen_scheme=False):
    files = case_files(case)
    reference = baseline_drf(read(files["drf"]))
    summary = read(files["summary"])
    saved_classes = read(files["classes"])
    reference_metabolites = {name: set(saved_classes.loc[saved_classes[name], "metabolite_id"])
                             for name in ("candidate", "linking")}
    models = [case["control_model"], case["experimental_model"]]
    state_ids = [set(next(iter(ensembles[model].values())).index) for model in models]
    reaction_ids = pd.Index(sorted(set.union(*state_ids)))
    aligned_reference = reference.set_index("reaction_id").reindex(reaction_ids).DRF_class
    reference_changed_ids = int(aligned_reference.isna().sum() + (~reference.reaction_id.isin(reaction_ids)).sum())
    states = [{name: flux.reindex(reaction_ids, fill_value=0).to_numpy() for name, flux in ensembles[model].items()}
              for model in models]

    cfg = yaml.safe_load(Path(case["config"]).read_text())
    excluded = set(cfg["pathway_filter"]["blacklist"])
    min_flux = cfg["analysis"].get("mc_dpfa_min_flux", 1e-3)
    ranked_paths = summary.Pathways.to_numpy()
    ranked_set = set(ranked_paths)
    mc_annotation = {rid: paths & ranked_set if frozen_scheme else paths - excluded
                     for rid, paths in annotation.items()}
    ranked_matrix = membership_matrix(reaction_ids, ranked_paths, annotation)
    reference_scores = summary.Y_dev.to_numpy()
    reference_called = set(ranked_paths[reference_scores >= T_Y])
    structure = structural_membership(case, mc_annotation)
    metabolite_memberships, degrees, turnovers = metabolite_inputs(case, mc_annotation, reaction_ids, states, structure)
    if frozen_scheme:
        assert metabolite_sets(read(files["mc"]), structure, reference_called, "SCC_adj",
                                  DEFAULT_SCC_EFFECT, TAU_F, reference) == reference_metabolites
        assert reference_changed_ids == 0
    pair_index = pd.MultiIndex.from_frame(structure[["metabolite_id", "Pathway Group"]])
    n_vectors = [len(vectors) for vectors in states]
    n_pairs = n_vectors[0] * n_vectors[1]
    if min(n_vectors) == 1 and max(n_vectors) == 1:
        coverage = "one_pair_only"
    elif min(n_vectors) == 1:
        coverage = "alternatives_on_one_side"
    else:
        coverage = "alternatives_on_both_sides"
    key = dict(dataset=case["Dataset"], contrast=case["Contrast"], n_control_vectors=n_vectors[0],
               n_experimental_vectors=n_vectors[1], n_pairs=n_pairs, coverage=coverage,
               reference_reaction_ids_differ=reference_changed_ids)
    rows = {test: [] for test in ("RR", "PR", "MR")}
    class_labels, score_rows = [], []
    candidate_counts, linking_counts = {}, {}
    for control, experimental in product(*states):
        # Reproduce production DRF clipping. Turnover below uses raw validated fluxes.
        flux = pd.DataFrame(dict(
            reaction_id=reaction_ids, flux_control=states[0][control], flux_experimental=states[1][experimental],
        ))
        for col in ("flux_control", "flux_experimental"):
            flux[col] = flux[col].where(flux[col].abs().ge(EPSILON_DEFAULT), 0.0)
        drf, background = adaptive_drf(flux)
        labels = drf.DRF_class.to_numpy()
        class_labels.append(labels)
        scores = drf.u_r.to_numpy() @ ranked_matrix
        score_rows.append(scores)
        called = set(ranked_paths[scores >= T_Y])
        comparable = aligned_reference.notna().to_numpy()
        pair = dict(**key, control_vector=control, experimental_vector=experimental)
        rows["RR"].append(dict(
            **pair, background=background, background_negligible=drf.attrs["background_negligible"],
            n_reactions_compared=int(comparable.sum()),
            n_class_changes=int((labels[comparable] != aligned_reference.to_numpy()[comparable]).sum()),
        ))
        rows["PR"].append(dict(
            **pair, **compare_sets("pathways", called, reference_called), **compare_scores(scores, reference_scores),
        ))

        fglob = (metabolite_memberships @ drf.u_r.gt(0).to_numpy(dtype=float)) / degrees
        scc, ratio = scc_adj_from_turnover(turnovers[1][experimental], turnovers[0][control],
                                          min_flux=min_flux, effect=DEFAULT_SCC_EFFECT)
        pairs = pd.DataFrame.from_dict(scc, orient="index", columns=["T_exp", "T_ctrl", "scc_adj", "pair_class"])
        pairs.index = pd.MultiIndex.from_tuples(pairs.index, names=pair_index.names)
        pairs["f_glob"] = pd.Series(fglob, index=pair_index)
        selected = metabolite_sets(pairs.reset_index(), structure, called, "scc_adj", DEFAULT_SCC_EFFECT, TAU_F, drf)
        rows["MR"].append(dict(**pair, r_tilde=ratio, **{
            metric: value for name, ids in selected.items()
            for metric, value in compare_sets(name, ids, reference_metabolites[name]).items()
        }))
        for counts, name in ((candidate_counts, "candidate"), (linking_counts, "linking")):
            for mid in selected[name]:
                counts[mid] = counts.get(mid, 0) + 1

    labels = np.asarray(class_labels)
    observed = [sorted(set(column)) for column in labels.T]
    scores = np.asarray(score_rows)
    ranks = pd.DataFrame(scores).rank(axis=1, ascending=False).to_numpy()
    called_counts = (scores >= T_Y).sum(axis=0)
    detail = {
        "RR": pd.DataFrame(dict(
            reaction_id=reaction_ids, reference_class=aligned_reference.to_numpy(),
            observed_classes=[";".join(classes) for classes in observed],
            n_observed_classes=[len(classes) for classes in observed],
        )),
        "PR": pd.DataFrame(dict(
            pathway=ranked_paths, reference_score=reference_scores, score_min=scores.min(axis=0),
            score_max=scores.max(axis=0), rank_min=ranks.min(axis=0), rank_max=ranks.max(axis=0),
            n_pairs_selected=called_counts,
        )),
        "MR": pd.DataFrame({"metabolite_id": sorted(set(structure.metabolite_id) | set(saved_classes.metabolite_id))}),
    }
    for name, counts in (("candidate", candidate_counts), ("linking", linking_counts)):
        detail["MR"][f"n_pairs_{name}"] = detail["MR"].metabolite_id.map(counts).fillna(0).astype(int)
        detail["MR"][f"reference_{name}"] = detail["MR"].metabolite_id.isin(reference_metabolites[name])
    return rows, {test: frame.assign(**key) for test, frame in detail.items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vectors", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--l1-relaxation", type=float, choices=L1_RELAXATIONS)
    parser.add_argument("--probes", type=int, default=6)
    args = parser.parse_args()
    ensembles = read_ensemble(args.vectors)
    annotation = pathway_map()
    relaxed = args.l1_relaxation is not None
    tests = ("PR", "MR") if relaxed else ("RR", "PR", "MR")
    if relaxed:
        expected = {f"probe_{i}" for i in range(1, args.probes + 1)}
        assert set(ensembles) == set(state_paths())
        assert all(set(vectors) == expected for vectors in ensembles.values())
    summaries = {test: [] for test in tests}
    details = {test: [] for test in summaries}
    for case in cases():
        rows, feature_details = paired_contrast(case, ensembles, annotation, frozen_scheme=relaxed)
        print(f"{case['Dataset']}/{case['Contrast']}: {len(rows['RR'])} joint pairs", flush=True)
        for test in summaries:
            summaries[test].extend(rows[test])
            details[test].append(feature_details[test])
    for test in summaries:
        summary = pd.DataFrame(summaries[test])
        detail = pd.concat(details[test], ignore_index=True)
        stem = "optima"
        if relaxed:
            stem = f"l1_{round(100 * args.l1_relaxation):02d}"
            summary["l1_relaxation"] = args.l1_relaxation
            detail["l1_relaxation"] = args.l1_relaxation
            assert summary.n_pairs.eq(args.probes ** 2).all()
        write(summary, args.output / TEST_DIR[test] / f"{stem}_summary.csv")
        write(detail, args.output / TEST_DIR[test] / f"{stem}_details.csv.gz")
