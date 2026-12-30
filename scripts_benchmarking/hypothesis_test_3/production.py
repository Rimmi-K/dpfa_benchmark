"""Exact tests and bootstrap intervals for the H3 concentration comparisons."""

import math
import numpy as np


def rank_test(x, y, force_conditional=False):
    """One-sided U, with exact conditional rank enumeration when ties occur."""
    from scipy.stats import mannwhitneyu, rankdata

    x, y = np.asarray(x, float), np.asarray(y, float)
    if not len(x) or not len(y):
        return np.nan, np.nan, "not_tested_empty_group"
    if not np.isfinite(np.r_[x, y]).all():
        raise ValueError("Nonfinite concentration change")
    if not force_conditional and len(np.unique(np.r_[x, y])) == len(x) + len(y):
        result = mannwhitneyu(x, y, alternative="greater", method="exact")
        return float(result.statistic), float(result.pvalue), "exact_Mann_Whitney_no_ties"
    # Each labelled chemical record is allocated once; doubled midranks are
    # integers. Count all rank-sum allocations, including their multiplicities.
    ranks = np.rint(2 * rankdata(np.r_[x, y], method="average")).astype(int)
    n = len(x)
    observed = int(ranks[:n].sum())
    dp = [{} for _ in range(n + 1)]
    dp[0][0] = 1
    for i, rank in enumerate(ranks):
        for k in range(min(n, i + 1), 0, -1):
            for value, count in list(dp[k - 1].items()):
                total = value + int(rank)
                dp[k][total] = dp[k].get(total, 0) + count
    denominator = math.comb(len(ranks), n)
    assert sum(dp[n].values()) == denominator
    p = sum(count for value, count in dp[n].items() if value >= observed) / denominator
    u = (observed - n * (n + 1)) / 2
    return float(u), float(p), "exact_conditional_label_permutation_midranks_DP"


def theta_interval(x, y, seed, resamples=20000):
    """Percentile bootstrap conditional on fixed classes and independent chemicals.

    This is NOT a network-aware interval and does not propagate assay errors.
    A singleton group cannot estimate its own between-chemical distribution.
    """
    x, y = np.asarray(x, float), np.asarray(y, float)
    if min(len(x), len(y)) < 2:
        return np.nan, np.nan, "not_estimated_singleton_or_empty_group"
    comparison = (x[:, None] > y).astype(float) + 0.5 * (x[:, None] == y)
    rng = np.random.default_rng(seed)
    wx = rng.multinomial(len(x), np.full(len(x), 1 / len(x)), size=resamples)
    wy = rng.multinomial(len(y), np.full(len(y), 1 / len(y)), size=resamples)
    values = np.einsum("bi,ij,bj->b", wx, comparison, wy, optimize=True) / (len(x) * len(y))
    if np.ptp(values) == 0:
        return np.nan, np.nan, "not_estimated_degenerate_empirical_bootstrap"
    low, high = np.quantile(values, [0.025, 0.975], method="linear")
    return float(low), float(high), "stratified_chemical_percentile_bootstrap_independence_assumption"


def planned_bh(pvalues, planned):
    """BH with the planned family size; unavailable tests remain NA, not invented p."""
    p = np.asarray(pvalues, float)
    valid = np.flatnonzero(np.isfinite(p))
    q = np.full(len(p), np.nan)
    if len(valid) > planned:
        raise ValueError("More tests than planned")
    if len(valid):
        order = valid[np.argsort(p[valid], kind="stable")]
        adjusted = p[order] * planned / np.arange(1, len(order) + 1)
        q[order] = np.minimum(1, np.minimum.accumulate(adjusted[::-1])[::-1])
    return q
