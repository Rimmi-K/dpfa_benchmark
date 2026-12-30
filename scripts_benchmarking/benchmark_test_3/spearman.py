"""Test continuous scores against Gerosa concentration changes on the Linking panel."""

import argparse
from functools import lru_cache
from pathlib import Path

from analyze import METHODS, OUT, ROOT, SCORE_DECIMALS, heatmap, plt
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, rankdata


H3 = ROOT / 'inputs/h3'
KEY = ['Contrast', 'Chemical_ID']
SIGNED_METHODS = ['mc-DPFA', 'DeltaFBA', 'Raw flux-sum', 'Centred flux-sum']
RESAMPLES = 9_999
SEED = 3026
MC_MIN_TURNOVER = .001


def assemble_scores(scores, assay, mc_files, dataset='Gerosa'):
    """Compute one growth-centred SCC per Linking compound from its merged turnover."""
    modeled = assay.loc[assay.Dataset.eq(dataset), KEY + ['Linking']]
    scores = scores.merge(modeled, on=KEY, how='left', validate='many_to_one')
    # The full chemical panel also contains compounds outside selected pathways.
    alternatives = scores.loc[scores.Linking.eq(True)].drop(columns='Linking')
    backgrounds = []
    for path in mc_files:
        ratios = pd.read_csv(path, usecols=['r_tilde'], float_precision='round_trip').r_tilde.unique()
        ratio, = ratios
        backgrounds.append((path.parent.parent.name, ratio))
    background = pd.DataFrame(backgrounds, columns=['Contrast', 'mcDPFA_r_tilde'])
    if set(background.Contrast) != set(alternatives.Contrast):
        raise ValueError('Expected mc-DPFA background for all benchmark contrasts')

    mc = alternatives.loc[alternatives.Method.eq('Raw flux-sum')].merge(
        background, on='Contrast', validate='many_to_one')
    # Native continuous turnover sums both sides of the balance.
    control = 2 * mc.Phi_control
    condition = 2 * mc.Phi_condition
    adjusted_control = mc.mcDPFA_r_tilde * control
    active = np.maximum(control, condition).ge(MC_MIN_TURNOVER)
    subfloor = np.minimum(control, condition).between(0, MC_MIN_TURNOVER, inclusive='neither')
    a = condition.mask(subfloor, condition.clip(lower=MC_MIN_TURNOVER))
    b = adjusted_control.mask(subfloor, adjusted_control.clip(lower=MC_MIN_TURNOVER))
    mc['Value'] = (a - b).div((a + b).where(active))
    mc['mcDPFA_numerator_phi'] = ((a - b) / 2).where(active)
    mc['Rank_score'] = mc.Value.abs()
    mc['Method'] = 'mc-DPFA'
    numerical = pd.concat([mc, alternatives], ignore_index=True)
    numerical[['Value', 'Rank_score']] = numerical[['Value', 'Rank_score']].round(SCORE_DECIMALS)
    numerical.set_index(KEY + ['Method'], verify_integrity=True)
    return numerical


@lru_cache(maxsize=None)
def permutations(n):
    rng = np.random.default_rng(SEED + n)
    return rng.permuted(np.broadcast_to(np.arange(n), (RESAMPLES, n)), axis=1)


def spearman_permutation(x, y):
    """Return observed rho, two-sided p, and the mean and central interval of the null."""
    if len(x) < 3 or x.nunique() < 2 or y.nunique() < 2:
        return (np.nan,) * 5
    a, b = rankdata(x), rankdata(y)
    a -= a.mean()
    b -= b.mean()
    scale = np.linalg.norm(a) * np.linalg.norm(b)
    observed = np.dot(a, b)
    null = np.einsum('ij,j->i', b[permutations(len(x))], a)
    p = (1 + np.count_nonzero(np.abs(null) >= abs(observed) - 1e-12)) / (1 + RESAMPLES)
    null_rho = null / scale
    low, high = np.quantile(null_rho, [.025, .975])
    return observed / scale, p, null_rho.mean(), low, high


def evaluate(scores):
    panels = scores.pivot(index=KEY, columns='Method', values='Rank_score')
    common = panels.dropna().index
    scores = scores.assign(Common=pd.MultiIndex.from_frame(scores[KEY]).isin(common))
    rows = []
    for panel in ('available', 'common'):
        for (contrast, method), group in scores.groupby(['Contrast', 'Method']):
            if panel == 'common':
                group = group[group.Common]
            data = group.dropna(subset=['Rank_score'])
            comparisons = [('magnitude', 'Rank_score', 'Concentration_abs_log2FC')]
            if method in SIGNED_METHODS:
                comparisons.append(('signed', 'Value', 'Concentration_log2FC'))
            for comparison, score, outcome in comparisons:
                rho, p, null_mean, null_low, null_high = spearman_permutation(data[score], data[outcome])
                rows.append(dict(Panel=panel, Comparison=comparison, Contrast=contrast, Method=method,
                                 N_scored=len(data), N_distinct_score=data[score].nunique(),
                                 N_distinct_concentration=data[outcome].nunique(),
                                 Spearman_rho=rho, Null_mean_rho=null_mean,
                                 Null_rho_Q025=null_low, Null_rho_Q975=null_high, P_permutation=p))
    tests = pd.DataFrame(rows)
    family = ['Panel', 'Comparison']
    tests['BH_q'] = np.nan
    valid = tests.P_permutation.notna()
    tests.loc[valid, 'BH_q'] = tests.loc[valid].groupby(family).P_permutation.transform(
        lambda p: false_discovery_control(p.to_numpy()))
    summary = tests.groupby(family + ['Method'], as_index=False).agg(
        Contrasts=('Spearman_rho', 'count'), Min_N=('N_scored', 'min'), Max_N=('N_scored', 'max'),
        Mean_rho=('Spearman_rho', 'mean'), Median_rho=('Spearman_rho', 'median'),
        Mean_null_rho=('Null_mean_rho', 'mean'),
        BH_q_le_005=('BH_q', lambda q: q.le(.05).sum()))
    return tests, summary, scores


def correlation_table(tests):
    """Return magnitude correlations on the common panel, ordered by method."""
    data = tests[tests.Panel.eq('common') & tests.Comparison.eq('magnitude')]
    table = data.pivot(index='Method', columns='Contrast', values='Spearman_rho')
    table.columns = table.columns.str.removesuffix('_vs_Glucose').str.removesuffix('_vs_RF')
    return table.reindex(METHODS).rename(index=METHODS, columns={'WT_0_7': 'WT 0.7 h⁻¹'})


def has_technical_reporter(tests):
    return 'Reporter_gene_input' in tests and tests.Reporter_gene_input.eq('p_value_technical').any()


REPORTER_TECHNICAL_NOTE = '* Reporter Metabolites uses p-values from technical replicates.'


def plot(tests, output):
    figure, ax = plt.subplots(figsize=(8, 4), layout='constrained')
    table = correlation_table(tests)
    table = table.loc[table.index.isin(tests.Method.map(METHODS))]
    title = 'Benchmark 3 · Linking metabolites on the common panel'
    if table.isna().all().all():
        title += ' (insufficient observations)'
    if has_technical_reporter(tests):
        reporter = METHODS['Reporter Metabolites']
        table = table.rename(index={reporter: f'{reporter}*'})
        figure.supxlabel(REPORTER_TECHNICAL_NOTE, fontsize=8, fontweight='normal')
    heatmap(figure, ax, table, title=title,
            limits=(-1, 1), cmap='RdBu_r', decimals=2,
            bar_label='Spearman ρ · expected permutation baseline: 0')
    (output / 'figures').mkdir(parents=True, exist_ok=True)
    figure.savefig(output / 'figures/spearman.pdf', metadata={'CreationDate': None, 'ModDate': None})
    figure.savefig(output / 'figures/spearman.png', dpi=180)
    plt.close(figure)


def write_results(tests, summary, scores, output):
    output.mkdir(parents=True, exist_ok=True)
    for name, table in [('spearman_by_contrast', tests), ('spearman_summary', summary),
                        ('spearman_scores', scores)]:
        table.to_csv(output / f'{name}.csv', index=False, na_rep='NA', float_format='%.17g')
    plot(tests, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scores', type=Path, default=OUT / 'native/chemical_scores.csv')
    parser.add_argument('--assay', type=Path, default=ROOT / 'results_benchmarking/h3/candidate/measured.csv')
    parser.add_argument('--mc-pairs', type=Path, nargs='+', default=sorted(
        (ROOT / 'results/main_init/gerosa/dpfa').glob('*/supplementary/turnover.csv')))
    parser.add_argument('--output', type=Path, default=OUT)
    args = parser.parse_args()
    scores = assemble_scores(pd.read_csv(args.scores, float_precision='round_trip'),
                             pd.read_csv(args.assay), args.mc_pairs)
    tests, summary, scores = evaluate(scores)
    write_results(tests, summary, scores, args.output)


if __name__ == '__main__':
    main()
