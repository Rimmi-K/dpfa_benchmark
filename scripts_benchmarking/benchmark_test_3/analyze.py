"""Compare selected metabolite lists with concentration rankings on Gerosa contrasts."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
import os
from pathlib import Path

os.environ.setdefault('MPLCONFIGDIR', '/tmp/dpfa-benchmark-3-matplotlib')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'results_benchmarking/b3'
METHODS = {
    'mc-DPFA': 'mc-DPFA',
    'DeltaFBA': 'ΔFBA',
    'Metano split ratio': 'Metano',
    'Reporter Metabolites': 'Reporter Met.',
    'Raw flux-sum': 'Raw flux-sum',
    'Centred flux-sum': 'Centred flux-sum',
}
SCORE_DECIMALS = 12


def top_k_weights(scores, k):
    """Expected top-k inclusion under uniform ordering of ties at the boundary."""
    weights = pd.Series(0., index=scores.index)
    if k:
        boundary = scores.nlargest(k).iloc[-1]
        higher = scores.gt(boundary)
        tied = scores.eq(boundary)
        weights[higher] = 1.
        weights[tied] = (k - higher.sum()) / tied.sum()
    return weights


def expected_ap(magnitude, weights, k):
    """Average standard AP over selections that break the single cutoff tie uniformly."""
    if not k:
        return np.nan
    ordered = pd.DataFrame({
        'Magnitude': magnitude, 'Weight': weights, 'Tied': weights.between(0, 1, inclusive='neither'),
    })
    groups = ordered.groupby('Magnitude', sort=True).agg(
        N=('Weight', 'size'), Y=('Weight', 'sum'), M=('Tied', 'sum')
    ).sort_index(ascending=False)
    positives = groups.Y.cumsum()
    # AP uses a product of the selected count in this concentration block and
    # the cumulative selected count. They covary when both contain cutoff ties.
    covariance = 0.
    tied = ordered.loc[ordered.Tied, 'Weight']
    if not tied.empty:
        probability = tied.iloc[0]
        if len(tied) < 2 or not np.allclose(tied, probability):
            raise ValueError('Expected a single group of partial selection weights')
        covariance = (probability * (1 - probability) * groups.M
                      * (len(tied) - groups.M.cumsum()) / (len(tied) - 1))
    return float(((groups.Y * positives + covariance) / groups.N.cumsum()).sum() / k)


def evaluate(scores):
    """Score each selected list on the experimental concentration ranking."""
    key = ['Contrast', 'Chemical_ID']
    reference_columns = ['Concentration_log2FC', 'Concentration_abs_log2FC', 'In_selected_pathways']
    reference = scores[key + reference_columns].drop_duplicates().set_index(key, verify_integrity=True)
    if not np.isfinite(reference[['Concentration_log2FC', 'Concentration_abs_log2FC']]).all().all():
        raise ValueError('Experimental fold changes must be finite')

    rankings, metrics, overlaps = [], [], []
    for contrast, rows in scores.groupby('Contrast', sort=False):
        panel = reference.loc[contrast]
        matrix = rows.pivot(index='Chemical_ID', columns='Method', values='Rank_score')
        if set(matrix.columns) != set(METHODS):
            raise ValueError(f'Expected the six benchmark methods in {contrast}')
        if np.isinf(matrix.to_numpy()).any() or not matrix['mc-DPFA'].isin([0, 1]).all():
            raise ValueError(f'Expected finite scores or NA and binary mc-DPFA Linking in {contrast}')
        matrix = matrix.reindex(columns=METHODS).round(SCORE_DECIMALS)
        in_paths = panel.In_selected_pathways.reindex(matrix.index)
        if in_paths.isna().any() or matrix.loc[~in_paths, 'mc-DPFA'].ne(0).any():
            raise ValueError(f'Unexpected mc-DPFA pathway membership or Linking status in {contrast}')
        matrix.loc[~in_paths, 'mc-DPFA'] = np.nan
        shared = matrix.dropna()
        budgets = {'available': int(matrix['mc-DPFA'].sum()), 'common': int(shared['mc-DPFA'].sum())}
        selections = {name: {} for name in budgets}

        for method in METHODS:
            ranks = pd.DataFrame({'Contrast': contrast, 'Method': method}, index=matrix.index)
            for name, candidates in [('available', matrix[method].dropna()), ('common', shared[method])]:
                k = budgets[name]
                n = len(candidates)
                if k > n:
                    raise ValueError(f'{method} has only {n} candidates for budget {k} in {contrast}')
                weights = top_k_weights(candidates, k)
                if not np.isclose(weights.sum(), k):
                    raise ValueError(f'Selection weights do not sum to k for {method} in {contrast}')
                selections[name][method] = weights
                magnitude = panel.Concentration_abs_log2FC.loc[candidates.index]
                ap = expected_ap(magnitude, weights, k)
                null = expected_ap(magnitude, pd.Series(k / n, index=candidates.index), k) if n else np.nan
                metrics.append(dict(Contrast=contrast, Method=method, Panel=name, N=n, Selected=k,
                                    AP=ap, Random_AP=null, AP_gain=ap - null))
                ranks[f'Method_rank_{name}'] = candidates.rank(ascending=False, method='average')
                ranks[f'Concentration_rank_{name}'] = magnitude.rank(ascending=False, method='average')
                ranks[f'Selection_weight_{name}'] = weights
            rankings.append(ranks.reset_index())

        for name, selected in selections.items():
            k = budgets[name]
            for first, second in combinations(METHODS, 2):
                first_list, second_list = selected[first].align(selected[second], fill_value=0)
                intersection = float(first_list.dot(second_list))
                overlaps.append(dict(Contrast=contrast, Panel=name, Method_1=first, Method_2=second,
                                     Selected=k, Expected_shared=intersection,
                                     Shared_fraction=intersection / k if k else np.nan))

    ranks = scores.drop(columns=['Rank_among_measured', 'Common_panel']).merge(
        pd.concat(rankings, ignore_index=True), on=key + ['Method'], validate='one_to_one'
    )
    per_contrast = pd.DataFrame(metrics)
    macro = (per_contrast.groupby(['Panel', 'Method'], sort=False, as_index=False)
             .agg(Contrasts=('AP', 'count'), Min_N=('N', 'min'), Max_N=('N', 'max'),
                  Min_selected=('Selected', 'min'), Max_selected=('Selected', 'max'),
                  Mean_AP=('AP', 'mean'), Mean_random_AP=('Random_AP', 'mean'),
                  Mean_AP_gain=('AP_gain', 'mean')))
    return ranks, per_contrast, macro, pd.DataFrame(overlaps)


def heatmap(figure, axis, values, *, title, limits, cmap, decimals, bar_label=None):
    image = axis.imshow(values.to_numpy(float), vmin=limits[0], vmax=limits[1], cmap=cmap,
                        interpolation='nearest', aspect='auto')
    axis.set_xticks(range(len(values.columns)), values.columns, rotation=40, ha='right')
    axis.set_yticks(range(len(values.index)), values.index)
    axis.tick_params(length=0)
    axis.spines[:].set_visible(False)
    axis.set_title(title, fontsize=11, fontweight='bold', pad=12)
    for (row, column), value in np.ndenumerate(values.to_numpy(float)):
        if not np.isfinite(value):
            axis.text(column, row, '–', ha='center', va='center', color='#62717b')
            continue
        red, green, blue, _ = image.cmap(image.norm(value))
        text_color = 'white' if .2126 * red + .7152 * green + .0722 * blue < .50 else '#172531'
        axis.text(column, row, f'{value:.{decimals}f}', ha='center', va='center', color=text_color,
                  fontsize=9)
    if bar_label is not None:
        figure.colorbar(image, ax=axis, orientation='horizontal', shrink=.80, pad=.14, label=bar_label)
    return image


def plot(per_contrast, overlaps, output):
    names = list(METHODS.values())
    paired = overlaps.loc[overlaps.Panel.eq('available')].groupby(
        ['Method_1', 'Method_2']
    ).Shared_fraction.mean()
    overlap = pd.DataFrame(np.eye(len(names)), index=names, columns=names)
    for (first, second), value in paired.items():
        overlap.loc[METHODS[first], METHODS[second]] = overlap.loc[METHODS[second], METHODS[first]] = value

    available = per_contrast.loc[per_contrast.Panel.eq('available')]
    titles = {contrast: contrast.removesuffix('_vs_Glucose') for contrast in available.Contrast.unique()}

    def values(field):
        return (available.pivot(index='Method', columns='Contrast', values=field)
                .reindex(index=METHODS, columns=titles).rename(index=METHODS, columns=titles))

    figure, axes = plt.subplots(1, 3, figsize=(18, 5.3), layout='constrained',
                                gridspec_kw={'width_ratios': [1, 1.2, 1.2]})
    figure.suptitle('Benchmark 3 — Are selected metabolites among the largest concentration changes?',
                    fontweight='bold')
    heatmap(figure, axes[0], overlap, title='Overlap of selected metabolites', limits=(0, 1),
            cmap='Blues', decimals=2, bar_label='Mean fraction shared')
    heatmap(figure, axes[1], values('AP'), title='Average precision on the concentration ranking',
            limits=(0, 1), cmap='Blues', decimals=2, bar_label='Average precision')
    gain = values('AP_gain')
    extent = max(.1, float(np.ceil(np.abs(gain.stack().to_numpy()).max(initial=0) * 10) / 10))
    heatmap(figure, axes[2], gain, title='Average precision above random selection',
            limits=(-extent, extent), cmap='RdBu_r', decimals=2, bar_label='AP minus expected random AP')
    output.mkdir(parents=True, exist_ok=True)
    figure.savefig(output / 'main.png', dpi=300)
    figure.savefig(output / 'main.svg', metadata={'Date': None})
    figure.savefig(output / 'main.pdf', metadata={'CreationDate': None, 'ModDate': None})
    plt.close(figure)


def write_report(output, ranks, per_contrast, macro):
    measured = ranks[['Contrast', 'Chemical_ID']].drop_duplicates()
    panel = per_contrast.loc[per_contrast.Panel.eq('available') & per_contrast.Method.eq('mc-DPFA')]
    shared = per_contrast.loc[per_contrast.Panel.eq('common') & per_contrast.Method.eq('mc-DPFA')]
    available = macro.loc[macro.Panel.eq('available')].set_index('Method').loc[list(METHODS)]
    common = macro.loc[macro.Panel.eq('common')].set_index('Method').loc[list(METHODS)]
    lines = [
        '# Benchmark 3 · Отбор метаболитов Linking', '',
        f'Gerosa, {len(panel)} контрастов с глюкозой и {len(measured)} однозначно сопоставленных '
        f'пар «метаболит × контраст». На доступных панелях каждый метод отбирает '
        f'{panel.Selected.min()}–{panel.Selected.max()} соединений на контраст. '
        f'Размер общей панели всех шести методов — {shared.N.sum()}.', '',
        '| Метод | AP на доступной панели | Случайная AP | Разница AP | AP на общей панели |',
        '|---|---:|---:|---:|---:|',
    ]
    for method, row in available.iterrows():
        lines.append(f'| {METHODS[method]} | {row.Mean_AP:.3f} | {row.Mean_random_AP:.3f} | '
                     f'{row.Mean_AP_gain:+.3f} | {common.loc[method, "Mean_AP"]:.3f} |')
    lines.extend([
        '', 'В каждом контрасте порядок задаёт измеренный модуль log₂ fold change. Положительные '
        'метки получают соединения, выбранные методом. Случайная AP — математическое ожидание '
        'при равновероятном выборе такого же числа соединений из доступной панели метода. '
        'Приведены средние по контрастам с равными весами.', '',
        '[Основная фигура](figures/main.pdf) · [Ранги и веса отбора](rankings.csv) · '
        '[AP по контрастам](metrics_by_contrast.csv) · [Совпадение списков](linking_overlap.csv)', '',
        'Результаты описательные. Соединения повторяются между контрастами, а контроль общий. '
        'Охват и обе панели представлены в [сводной таблице](summary_by_method.csv).',
    ])
    (output / 'report.md').write_text('\n'.join(lines) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scores', type=Path, default=OUT / 'native/metabolite_scores.csv')
    parser.add_argument('--output', type=Path, default=OUT)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    scores = pd.read_csv(args.scores, float_precision='round_trip')
    ranks, metrics, macro, overlaps = evaluate(scores)
    for name, table in {'rankings': ranks, 'metrics_by_contrast': metrics,
                        'summary_by_method': macro, 'linking_overlap': overlaps}.items():
        table.to_csv(args.output / f'{name}.csv', index=False, na_rep='NA', float_format='%.12g')
    plot(metrics, overlaps, args.output / 'figures')
    write_report(args.output, ranks, metrics, macro)
    common = metrics.loc[metrics.Panel.eq('common') & metrics.Method.eq('mc-DPFA')]
    audit = dict(status='PASS', source_sha256=sha256(args.scores.read_bytes()).hexdigest(),
                 contrasts=len(common), methods=list(METHODS), common_pairs=int(common.N.sum()),
                 metric="average precision on concentration ranks", null="uniform fixed-size selection",
                 ranking_score_decimals=SCORE_DECIMALS)
    (args.output / 'verification.json').write_text(json.dumps(audit, indent=2) + '\n')


if __name__ == '__main__':
    main()
