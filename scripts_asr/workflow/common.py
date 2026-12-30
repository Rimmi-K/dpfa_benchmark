"""Frozen Adaptive tINIT inputs and reusable comparisons for ASR."""
import json
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.stats import hypergeom

from dpfa.mcdpfa.specificity import informative_reaction_ids
from dpfa.mcdpfa.core import build_structural_membership, classify_metabolite_nodes
from dpfa.utils.flux_utils import EPSILON_DEFAULT, classify_canberra_magnitude
from dpfa.working_values import T_Y, TAU_F
from dpfa.utils.turnover import DEFAULT_SCC_EFFECT
from inputs import GRAPH

EPSILONS = [1e-6, 1e-5, 1e-4, 1e-3, 1e-2]
Y_THRESHOLDS = [0.5, 0.75, T_Y, 1.25, 1.5, 2.0]
SCC_THRESHOLDS = [0.1, 0.15, DEFAULT_SCC_EFFECT, 0.25, 0.3]
FGLOB_THRESHOLDS = [0.03, 0.05, TAU_F, 0.1, 0.15, 0.2]


def read(path):
    return pd.read_csv(path, float_precision="round_trip")


def read_model(path):
    return json.loads(Path(path).read_text())


def pathway_map():
    nodes = read(GRAPH / "nodes.csv").query("type == 'pathway'").set_index("id")["name"]
    membership = read(GRAPH / "edges.csv").query("relation == 'PART_OF'").assign(
        pathway=lambda rows: rows.target.map(nodes)
    )
    return membership.dropna(subset=["pathway"]).groupby("source").pathway.agg(set).to_dict()


def membership_matrix(reactions, pathways, annotation):
    indices = {pathway: idx for idx, pathway in enumerate(pathways)}
    positions = [(i, indices[p]) for i, rid in enumerate(reactions)
                 for p in annotation.get(rid, ()) if p in indices]
    rows, cols = zip(*positions) if positions else ([], [])
    return csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(reactions), len(pathways)))


def adaptive_drf(fluxes, epsilon=EPSILON_DEFAULT):
    with warnings.catch_warnings():
        # The classifier records the same condition in background_negligible.
        warnings.filterwarnings("ignore", message="DRF background is numerically compatible with zero")
        return classify_canberra_magnitude(fluxes, epsilon=epsilon)


def baseline_drf(drf):
    adaptive, _ = adaptive_drf(drf[["reaction_id", "flux_control", "flux_experimental"]])
    # Frozen tables predate the sign-based split of Counter at exactly zero background.
    legacy_zero = drf.C_tilde.eq(0) & adaptive.C_tilde.eq(0) & drf.DRF_class.eq("Counter")
    expected_classes = drf.DRF_class.mask(legacy_zero & drf.C_adj.gt(0), "Major")
    expected_classes = expected_classes.mask(legacy_zero & drf.C_adj.lt(0), "Minor")
    if not adaptive.DRF_class.equals(expected_classes):
        raise ValueError("Current Adaptive DRF classes differ from the frozen baseline")
    np.testing.assert_allclose(adaptive.u_r, drf.u_r, atol=1e-12, rtol=0)
    return adaptive


def background_checks(drf, matrix, pathway_scores):
    adaptive = baseline_drf(drf)
    np.testing.assert_allclose(adaptive.u_r.to_numpy() @ matrix, pathway_scores, atol=1e-11, rtol=0)
    return drf.assign(DRF_class=adaptive.DRF_class)


def structural_membership(case, annotation, pathways=None):
    return build_structural_membership(
        read_model(case["control_model"]), read_model(case["experimental_model"]),
        annotation.get, pathways_filter=pathways,
    )


def metabolite_sets(pairs, structure, selected, score, scc, fglob, drf):
    passes = pairs[score].abs().ge(scc)
    if fglob is not None:
        passes &= pairs.f_glob.ge(fglob)
    nodes = classify_metabolite_nodes(
        pairs.assign(passes=passes), selected, structural_membership=structure,
        informative_reactions=informative_reaction_ids(drf),
    )
    return {name: set(nodes.loc[nodes[name], "metabolite_id"]) for name in ("candidate", "linking")}


def compare_sets(prefix, selected, reference):
    union = selected | reference
    return {
        f"n_{prefix}": len(selected),
        f"{prefix}_added": len(selected - reference),
        f"{prefix}_lost": len(reference - selected),
        f"{prefix}_jaccard": len(selected & reference) / len(union) if union else 1.0,
    }


def compare_scores(values, baseline):
    values, baseline = pd.Series(values), pd.Series(baseline)
    delta = (values - baseline).abs()
    return {
        "score_mae": delta.mean(),
        "score_max_change": delta.max(),
        "rank_spearman": values.rank().corr(baseline.rank()),
    }


def ora(matrix, active, informative):
    in_background = np.asarray(active, dtype=bool)
    hits = np.asarray(informative, dtype=bool) & in_background
    n_total, n_hits = int(in_background.sum()), int(hits.sum())
    pathway_background = np.asarray(in_background.astype(int) @ matrix, dtype=int)
    pathway_hits = np.asarray(hits.astype(int) @ matrix, dtype=int)
    p = hypergeom.sf(pathway_hits - 1, n_total, n_hits, pathway_background) if n_total else np.ones(matrix.shape[1])
    order = np.argsort(p)
    q = np.empty_like(p)
    q[order] = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1].clip(0, 1)
    return p, q, pathway_hits


def write(rows, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    suffix = "".join(path.suffixes)
    temporary = path.with_name(f".{path.stem}.tmp{suffix}")
    pd.DataFrame(rows).to_csv(temporary, index=False, float_format="%.17g")
    temporary.replace(path)
