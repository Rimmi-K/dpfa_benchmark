"""Sweep Adaptive DPFA thresholds on saved GS-DFA OptGP draws."""
import argparse
from functools import lru_cache
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from common import (
    DEFAULT_SCC_EFFECT, EPSILON_DEFAULT, EPSILONS, TAU_F, T_Y, adaptive_drf,
    background_checks, compare_sets, metabolite_sets, membership_matrix, pathway_map,
    read, read_model, structural_membership, write,
)
from dpfa.utils.turnover import scc_adj_from_turnover
from inputs import case_files, cases
from robustness import metabolite_inputs

sys.path.insert(0, str(ROOT / "scripts_benchmarking/benchmark_test_2"))
from analyze import OUT, load_scores, rank_scores, tie_aware_ap

SAMPLES = Path("inputs/asr/optgp")
REFERENCE_NAMES = ("inclusive",)
METRICS = (
    "n_pathways", "pathways_jaccard", "n_linking", "linking_jaccard",
    "on_share", "off_share", "on_off_share", "expected_share", "inactive_share",
    "on_off_active_share", "expected_active_share",
)


@lru_cache(maxsize=None)
def aggregate_state(dataset, model_path, condition):
    path = SAMPLES / dataset.lower() / f"{condition.lower()}.npz"
    with np.load(path, allow_pickle=True) as saved:  # Archived reaction IDs use object arrays.
        ids = pd.Index(saved["reactions"], name="reaction_id")
        samples = saved["samples"].astype(np.float64)
        chains = len(np.unique(saved["chain"]))
        sampler = str(saved["sampler"])
    model = read_model(model_path)
    reactions = {r["id"]: r for r in model["reactions"]}
    if (sampler != "optgp" or not ids.is_unique or set(ids) != set(reactions)
            or samples.shape != (5000, len(ids)) or chains != 2 or not np.isfinite(samples).all()):
        raise ValueError(f"Unexpected OptGP input or model coverage in {path}")
    values = pd.DataFrame({"mean": samples.mean(axis=0), "median": np.median(samples, axis=0)}, index=ids)

    # Componentwise aggregation may break joint steady-state feasibility.
    metabolite_ids = {m["id"]: i for i, m in enumerate(model["metabolites"])}
    entries = [(metabolite_ids[mid], j, coeff) for j, rid in enumerate(ids)
               for mid, coeff in reactions[rid]["metabolites"].items()]
    rows, cols, coeffs = zip(*entries)
    stoich = coo_matrix((coeffs, (rows, cols)), shape=(len(metabolite_ids), len(ids))).tocsr()
    residual = np.abs(stoich @ values.to_numpy())
    lower = np.array([reactions[rid]["lower_bound"] for rid in ids])
    upper = np.array([reactions[rid]["upper_bound"] for rid in ids])
    bound_error = np.maximum(0, np.maximum(lower[:, None] - values.to_numpy(), values.to_numpy() - upper[:, None]))
    diagnostics = pd.DataFrame({
        "aggregation": values.columns, "max_abs_Sv": residual.max(axis=0),
        "n_abs_Sv_gt_1e_3": (residual > 1e-3).sum(axis=0),
        "max_bound_violation": bound_error.max(axis=0),
    }).assign(dataset=dataset, condition=condition, n_draws=len(samples), n_chains=chains,
              n_reactions=len(ids), source=str(path))
    return values, diagnostics


def contrast_rows(case, annotation, panel, targets):
    dataset, contrast = case["Dataset"], case["Contrast"]
    experimental, control = contrast.split("_vs_")
    states = [aggregate_state(dataset, case[key], condition)[0] for key, condition in
              [("control_model", control), ("experimental_model", experimental)]]
    files = case_files(case)
    baseline = read(files["drf"])
    summary = read(files["summary"])
    paths, scores = summary.Pathways.to_numpy(), summary.Y_dev.to_numpy()
    reference_called = set(paths[scores >= T_Y])
    reference_linking_table = read(files["classes"])
    reference_linking = set(reference_linking_table.loc[reference_linking_table.linking, "metabolite_id"])
    matrix = membership_matrix(baseline.reaction_id, paths, annotation)
    baseline = background_checks(baseline, matrix, scores)
    if set(baseline.reaction_id) != set(states[0].index) | set(states[1].index):
        raise ValueError(f"Different reaction universes for {dataset}/{contrast}")
    np.testing.assert_allclose(panel.score, panel.pathway.map(dict(zip(paths, scores))), atol=2e-14, rtol=0)
    assert set(panel.loc[panel.pathway_call.fillna(False), "pathway"]) == reference_called

    cfg = yaml.safe_load(Path(case["config"]).read_text())
    min_flux = cfg["analysis"].get("mc_dpfa_min_flux", 1e-3)
    ranked_paths = set(paths)
    mc_annotation = {rid: groups & ranked_paths for rid, groups in annotation.items()}
    structure = structural_membership(case, mc_annotation)
    aligned = [state.reindex(baseline.reaction_id, fill_value=0) for state in states]
    vectors = [
        {"pfba": baseline[col].to_numpy(), **{name: state[name].to_numpy() for name in state}}
        for col, state in zip(["flux_control", "flux_experimental"], aligned)
    ]
    memberships, degrees, turnovers = metabolite_inputs(
        case, mc_annotation, baseline.reaction_id,
        [{name: state[name].to_numpy() for name in state} for state in aligned], structure,
    )
    pair_index = pd.MultiIndex.from_frame(structure[["metabolite_id", "Pathway Group"]])
    flux_outputs = []

    for aggregation in ("pfba", "median", "mean"):
        flux = pd.DataFrame(dict(
            reaction_id=baseline.reaction_id, flux_control=vectors[0][aggregation],
            flux_experimental=vectors[1][aggregation],
        ))
        if aggregation != "pfba":
            flux_outputs.append(flux.assign(dataset=dataset, contrast=contrast, aggregation=aggregation))
        # As in the joint pFBA ASR, turnover uses full signed vectors, with the
        # independent mc-DPFA turnover floor. Epsilon acts through the DRF.
        if aggregation == "pfba":
            frozen_pairs = read(files["mc"])
            ratio = frozen_pairs.r_tilde.dropna().unique().item()
            linking = metabolite_sets(frozen_pairs, structure, reference_called, "SCC_adj",
                                                      DEFAULT_SCC_EFFECT, TAU_F, baseline)["linking"]
            assert linking == reference_linking, (dataset, contrast, linking ^ reference_linking)
        else:
            scc, ratio = scc_adj_from_turnover(turnovers[1][aggregation], turnovers[0][aggregation],
                                              min_flux=min_flux, effect=DEFAULT_SCC_EFFECT)
            pairs = pd.DataFrame.from_dict(scc, orient="index", columns=["T_exp", "T_ctrl", "scc_adj", "pair_class"])
            pairs.index = pd.MultiIndex.from_tuples(pairs.index, names=pair_index.names)
        for epsilon in [EPSILON_DEFAULT] if aggregation == "pfba" else EPSILONS:
            drf, background = adaptive_drf(flux, epsilon=epsilon)
            ydev = drf.u_r.to_numpy() @ matrix
            called = set(paths[ydev >= T_Y])
            if aggregation == "pfba":
                assert called == reference_called, (dataset, contrast, called ^ reference_called)
                ranking = panel
            else:
                fractions = (memberships @ drf.u_r.gt(0).to_numpy(dtype=float)) / degrees
                table = pairs.assign(f_glob=pd.Series(fractions, index=pair_index)).reset_index()
                linking = metabolite_sets(table, structure, called, "scc_adj",
                                                      DEFAULT_SCC_EFFECT, TAU_F, drf)["linking"]
                ranking = rank_scores(panel.assign(score=panel.pathway.map(dict(zip(paths, ydev)))))
            ap = {f"ap_{name}": tie_aware_ap(ranking, target.get((dataset, contrast), set()))
                  for name, target in targets.items()}
            labels = drf.DRF_class
            on, off, expected, inactive = (int(labels.eq(label).sum()) for label in ("On", "Off", "Expected", "Inactive"))
            n = len(labels)
            yield dict(dataset=dataset, contrast=contrast, aggregation=aggregation, epsilon=epsilon,
                       n_reactions=n, n_on=on, n_off=off, n_expected=expected, n_inactive=inactive,
                       on_share=on/n, off_share=off/n, on_off_share=(on+off)/n,
                       expected_share=expected/n, inactive_share=inactive/n,
                       on_off_active_share=(on+off)/(n-inactive), expected_active_share=expected/(n-inactive),
                       C_tilde=background, r_tilde=ratio,
                       **compare_sets("pathways", called, reference_called),
                       **compare_sets("linking", linking, reference_linking),
                       selected_pathway_ids=";".join(sorted(panel.loc[panel.pathway.isin(called), "KEGG_ID"])),
                       linking_metabolite_ids=";".join(sorted(linking)), **ap)
    yield pd.concat(flux_outputs, ignore_index=True)


def summarise(details):
    pooled = details.assign(dataset="All")
    rows = []
    for (dataset, aggregation, epsilon), group in pd.concat([details, pooled]).groupby(
        ["dataset", "aggregation", "epsilon"]
    ):
        row = dict(dataset=dataset, aggregation=aggregation, epsilon=epsilon, n_contrasts=len(group))
        for metric in METRICS:
            for name, q in [("q1", 0.25), ("median", 0.5), ("q3", 0.75)]:
                row[f"{metric}_{name}"] = group[metric].quantile(q)
        for name in REFERENCE_NAMES:
            ap = group[f"ap_{name}"]
            row.update({f"map_{name}": ap.mean(), f"n_ap_{name}": ap.count()})
        rows.append(row)
    summary = pd.DataFrame(rows)
    baseline = summary.loc[summary.aggregation.eq("pfba")].set_index("dataset")
    for name in REFERENCE_NAMES:
        summary[f"delta_map_{name}_vs_pfba"] = summary[f"map_{name}"] - summary.dataset.map(baseline[f"map_{name}"])
        frozen = read(OUT / name / "dataset_summary.csv").query("method == 'DPFA'").set_index("dataset")
        np.testing.assert_allclose(baseline.loc[frozen.index, f"map_{name}"], frozen.MAP_full, atol=1e-14, rtol=0)
    return summary


def main(output):
    annotation = pathway_map()
    frozen = load_scores().query("method == 'DPFA'")
    targets = {name: read(OUT / name / "reference.csv").groupby(["dataset", "contrast"]).KEGG_ID.agg(set).to_dict()
               for name in REFERENCE_NAMES}
    details, vectors, state_diagnostics = [], [], {}
    for case in cases():
        dataset, contrast = case["Dataset"], case["Contrast"]
        panel = frozen.loc[frozen.dataset.eq(dataset) & frozen.contrast.eq(contrast)]
        *rows, flux = contrast_rows(case, annotation, panel, targets)
        details.extend(rows)
        vectors.append(flux)
        experimental, control = contrast.split("_vs_")
        for key, condition in [("control_model", control), ("experimental_model", experimental)]:
            state_diagnostics[dataset, condition] = aggregate_state(dataset, case[key], condition)[1]
        print(f"{dataset}/{contrast}: pFBA checked, 10 OptGP runs", flush=True)
    details = pd.DataFrame(details)
    summary = summarise(details)
    assert len(details) == 132 and len(summary) == 33 and len(state_diagnostics) == 14
    write(summary, output / "threshold_summary.csv")
    write(details, output / "per_contrast.csv")
    write(pd.concat(vectors, ignore_index=True), output / "contrast_flux_vectors.csv.gz")
    write(pd.concat(state_diagnostics.values(), ignore_index=True), output / "aggregate_diagnostics.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results_asr/additional_test_pFBA"))
    main(parser.parse_args().output)
