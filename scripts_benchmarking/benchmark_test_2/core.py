"""Pure numerical helpers. No optimizer, DPFA imports, or cache-mutating loaders."""

from __future__ import annotations
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

GS_NATIVE = "GS-DFA + author enrichment"
GS_ORA = "GS-DFA + upper-tail ORA"


def tie_aware_ap(ranking, expected, limit=None):
    """Expected AP for uniform within-tie order, optionally stopping at Top-N."""
    if not expected:
        return np.nan
    positives_before = positions_before = 0
    total_precision = 0.0
    for _, block in ranking.groupby("rank", sort=True):
        size = len(block)
        take = size if limit is None else min(size, limit - positions_before)
        if take <= 0:
            break
        positives = block.KEGG_ID.isin(expected).sum()
        if positives:
            positions = np.arange(1, take + 1)
            previous_hits = (positions - 1) * (positives - 1) / (size - 1) if size > 1 else 0
            total_precision += (positives / size) * np.sum(
                (positives_before + 1 + previous_hits) / (positions_before + positions)
            )
        positions_before += take
        positives_before += positives
    return total_precision / len(expected)


FREQUENCY_THRESHOLD = 6


def frequent_pathways(reference):
    # Count each contrast once across both datasets, before any removal.
    frequency = reference.drop_duplicates(["dataset", "contrast", "KEGG_ID"]).KEGG_ID.value_counts()
    return set(frequency.index[frequency - 1 >= FREQUENCY_THRESHOLD])


def frequency_comparison(rankings, reference):
    """Compare full and filtered AP on the same nonempty Inclusive references."""
    keys = ["dataset", "contrast"]
    targets = reference.groupby(keys).KEGG_ID.agg(set).to_dict()
    frequent = frequent_pathways(reference)
    rows = []
    for (dataset, contrast, method), group in rankings.groupby(keys + ["method"]):
        full = targets.get((dataset, contrast), set())
        removed = full & frequent
        retained = full - removed
        ranking = group.dropna(subset=["rank"])
        # tie_aware_ap uses the order and size of the remaining blocks, not rank gaps.
        filtered = ranking.loc[~ranking.KEGG_ID.isin(removed)]
        rows.append(
            dict(
                dataset=dataset,
                contrast=contrast,
                method=method,
                n_full=len(full),
                n_filtered=len(retained),
                removed_ids=";".join(sorted(removed)),
                retained_ids=";".join(sorted(retained)),
                AP_full=tie_aware_ap(ranking, full),
                AP_filtered=tie_aware_ap(filtered, retained),
            )
        )
    detail = pd.DataFrame(rows)
    paired = detail.loc[detail.n_filtered.gt(0)]
    summary = paired.groupby(["dataset", "method"], as_index=False).agg(
        n_contrasts=("contrast", "size"), MAP_full=("AP_full", "mean"), MAP_filtered=("AP_filtered", "mean")
    )
    return detail, summary


def bh(p):
    p = np.asarray(p, dtype=float)
    out = np.full(len(p), np.nan)
    valid = np.isfinite(p)
    a = p[valid]
    if len(a):
        order = np.argsort(a, kind="stable")
        q = np.minimum.accumulate((a[order] * len(a) / np.arange(1, len(a) + 1))[::-1])[::-1]
        v = np.empty(len(a))
        v[order] = np.minimum(q, 1.0)
        out[valid] = v
    return out


def ora(sets, universe, hits, *, empty_pathway_p=np.nan):
    universe, hits = set(universe), set(hits) & set(universe)
    rows = []
    for key, members in sorted(sets.items()):
        members = set(members) & universe
        h = len(members & hits)
        p = hypergeom.sf(h - 1, len(universe), len(members), len(hits)) if members else empty_pathway_p
        rows.append(
            {
                "pathway_id": key,
                "p_value": p,
                "n_members": len(members),
                "n_hits": h,
                "n_universe": len(universe),
                "n_changed": len(hits),
                "hit_reactions": ";".join(map(str, sorted(members & hits))),
            }
        )
    df = pd.DataFrame(rows)
    df["adjusted_p_value"] = bh(df.p_value)
    df["pathway_call"] = df.adjusted_p_value < 0.05
    return df


def rank_scores(df):
    """Use midranks for scores and include a top-k tie only if the entire block fits."""
    ranked = df.copy()
    valid = (
        ranked.structurally_available
        & ranked.tested
        & ranked.score.notna()
        & ~ranked.status.isin(["failed", "not_tested", "unavailable"])
    )
    scores = ranked.loc[valid, "score"]
    for column, method in [("rank", "average"), ("best_rank", "min"), ("worst_rank", "max")]:
        ranked[column] = np.nan
        ranked.loc[valid, column] = scores.rank(method=method, ascending=False)
    ranked["percentile_rank"] = np.nan
    ranked["n_rankable"] = len(scores)
    ranked.loc[valid, "percentile_rank"] = (
        (ranked.loc[valid, "rank"] - 1) / (len(scores) - 1) if len(scores) > 1 else 0.0
    )
    for k in (5, 10):
        ranked[f"top{k}"] = ranked.worst_rank.le(k).astype("boolean").where(valid)
    return ranked.sort_values(["rank", "pathway_id"], ignore_index=True)


def method_metrics(df, expected):
    eligible = set(expected) & set(df.loc[df.structurally_available, "pathway_id"])
    ranked = set(df.loc[df["rank"].notna(), "pathway_id"])
    called = set(df.loc[df.pathway_call.astype("boolean").fillna(False), "pathway_id"])
    failed = not len(ranked)
    out = {
        "n_expected_total": len(expected),
        "n_expected_eligible": len(eligible),
        "n_expected_ranked": len(eligible & ranked),
        "n_expected_called": len(eligible & called) if not failed else np.nan,
        "n_structurally_available": int(df.structurally_available.sum()),
        "n_rankable": len(ranked),
        "n_pathway_calls": len(called & set(df.loc[df.structurally_available, "pathway_id"]))
        if df.pathway_call.notna().any()
        else np.nan,
        "n_native_pathway_calls": df.n_native_pathway_calls.iloc[0]
        if "n_native_pathway_calls" in df
        else (len(called) if df.pathway_call.notna().any() else np.nan),
        "coverage": len(ranked) / df.structurally_available.sum()
        if df.structurally_available.any()
        else np.nan,
        "expected_coverage": len(eligible & ranked) / len(eligible) if eligible else np.nan,
        "evaluation_status": ("Not evaluable" if not eligible else ("Failed" if failed else "Evaluable")),
    }
    for k in (5, 10):
        recovered = eligible & set(df.loc[df[f"top{k}"].fillna(False), "pathway_id"])
        out[f"recovered_at_{k}"] = len(recovered)
        out[f"Recall_at_{k}"] = len(recovered) / len(eligible) if eligible and not failed else np.nan
    return out
