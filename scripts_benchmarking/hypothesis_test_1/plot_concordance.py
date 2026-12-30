"""Build the four-panel H1 DRF experimental concordance figure and its data."""

import argparse
import os
from pathlib import Path

os.environ.setdefault('MPLCONFIGDIR', '/tmp/dpfa-h1-matplotlib')

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MultipleLocator, PercentFormatter

from analyze import DRF_TYPES, OUT, ROOT, SOURCE
from dpfa.utils import flux_utils
from permutation_test import (
    CLASS_COLUMNS, DEFAULT_PERMUTATIONS, DEFAULT_SEED, build_blocks, plt,
    prepare, sample_by_contrast,
)


MODEL_CLASSES = DRF_TYPES[:6]
MODEL_COLOR = '#176f86'
NULL_COLOR = '#a0afbb'


def coverage(panel, background_audit):
    full_counts = pd.Series(0, index=DRF_TYPES, dtype=int)
    for row in background_audit.itertuples():
        fluxes = pd.read_csv(ROOT / row.Model_background_source, float_precision='round_trip')
        background = (row.Model_C_tilde, row.Model_C_tilde_minus, row.Model_C_tilde_plus)
        calls, _ = flux_utils.classify_canberra_magnitude(fluxes, background=background)
        full_counts += calls.DRF_class.value_counts().reindex(DRF_TYPES, fill_value=0)
    measured = panel.Model_DRF_class.value_counts().reindex(DRF_TYPES, fill_value=0)
    return pd.DataFrame({
        'Panel_pairs': measured, 'Network_pairs': full_counts,
        'Coverage_pct': 100 * measured / full_counts.replace(0, np.nan),
    }).rename_axis('DRF_class')


def concordance(panel, confusion):
    data = prepare(panel)
    keys = data.groupby(['Dataset', 'Contrast']).size().index
    labels = pd.Index(pd.unique(data[CLASS_COLUMNS].to_numpy().ravel()))
    codes = labels.get_indexer(MODEL_CLASSES)
    blocks, inactive = build_blocks(data, [CLASS_COLUMNS], keys)
    # Keep the original class channel for the unchanged Inactive rejection rule.
    # Each added channel matches only when both sides have its focal class.
    augmented = [
        (columns, np.concatenate([mfa, np.where(mfa == codes, 0, 1)], axis=-1),
         np.concatenate([model, np.where(model == codes, 0, 2)], axis=-1))
        for columns, mfa, model in blocks
    ]
    samples = sample_by_contrast(augmented, inactive, len(keys), len(codes) + 1,
                                 DEFAULT_PERMUTATIONS, DEFAULT_SEED).sum(axis=1)
    counts = confusion.loc[:, MODEL_CLASSES].sum()
    observed = np.array([confusion.loc[c, c] for c in MODEL_CLASSES])
    null = samples[:, 1:]
    tail = (null >= observed).sum(axis=0)
    result = pd.DataFrame({
        'Model_pairs': counts, 'Matches': observed,
        'Observed_pct': 100 * observed / counts,
        'Null_mean_matches': null.mean(axis=0),
        'Null_mean_pct': 100 * null.mean(axis=0) / counts,
        'Permutations': DEFAULT_PERMUTATIONS, 'Seed': DEFAULT_SEED,
        'N_at_least_observed': tail, 'P_one_sided': (tail + 1) / (len(null) + 1),
    }).rename_axis('Model_DRF_class')
    ordered = result.P_one_sided.sort_values()
    result['P_Holm'] = (ordered * np.arange(len(ordered), 0, -1)).cummax().clip(upper=1)
    return result


def numeric_score(rows, source):
    classes = rows[f'{source}_DRF_class']
    score = rows[f'{source}_C_adj'].copy().astype(float)
    structural = classes.map({'On': 1., 'Off': -1., 'Inactive': 0.})
    score.loc[structural.notna()] = structural.dropna()
    reversed_ = classes.eq('Reversed')
    condition = rows.loc[reversed_, f'{source}_condition']
    direction = rows.loc[reversed_, f'{source}_direction']
    expected_sign = direction.map({'positive_to_negative': -1, 'negative_to_positive': 1})
    if not np.sign(condition).eq(expected_sign).all():
        raise ValueError(f'{source}: reversal labels disagree with signed condition flux')
    score.loc[reversed_] = np.sign(condition)
    if not (score.notna() & score.between(-1, 1)).all():
        raise ValueError(f'{source}: expected a score in [-1, 1] for every discordant row')
    return score


def discrepancies(panel, fluxes):
    keys = ['Dataset', 'Contrast', 'Indicator', 'Mapping']
    fields = ['MFA_control', 'MFA_condition', 'Model_control', 'Model_condition']
    labels = [*CLASS_COLUMNS, 'MFA_direction', 'Model_direction', 'MFA_C_adj', 'Model_C_adj']
    rows = panel.loc[panel.Class_agreement.eq(False), keys + labels].merge(
        fluxes[keys + fields], on=keys, validate='one_to_one', how='left',
    )
    if not np.isfinite(rows[fields]).all(axis=None):
        raise ValueError('Missing signed fluxes in a discordant H1 pair')
    for source in ('Model', 'MFA'):
        rows[f'{source}_DRF_score'] = numeric_score(rows, source)
    rows['D_r'] = (rows.Model_DRF_score - rows.MFA_DRF_score).abs()
    return rows


def panel_title(axis, letter, title):
    axis.set_title(f'{letter}  {title}', loc='left', fontweight='bold', pad=12)


def style_y(axis, label, step, limit, percentage=False):
    axis.set(ylabel=label, ylim=(0, limit))
    axis.yaxis.set_major_locator(MultipleLocator(step))
    if percentage:
        axis.yaxis.set_major_formatter(PercentFormatter(100, decimals=0))
    axis.set_axisbelow(True)
    axis.grid(axis='y', color='#e4eaee', linewidth=.8)
    axis.spines[['top', 'right']].set_visible(False)
    axis.tick_params(axis='x', length=0, labelsize=7.8)


def plot_coverage(axis, data):
    bars = axis.bar(data.index, data.Coverage_pct, width=.63, color=MODEL_COLOR)
    labels = [f'{n:,}/{total:,}' for n, total in zip(data.Panel_pairs, data.Network_pairs)]
    axis.bar_label(bars, labels=labels, padding=4, fontsize=8)
    style_y(axis, 'Model pairs in H1', 10, 48, percentage=True)
    panel_title(axis, 'A', 'Experimental coverage of DRF classes')


def plot_concordance(axis, data):
    x = np.arange(len(data))
    axis.bar(x - .18, data.Observed_pct, .34, color=MODEL_COLOR, label='Observed')
    axis.bar(x + .18, data.Null_mean_pct, .34, color=NULL_COLOR, label='Permutation mean')
    for i, row in enumerate(data.itertuples()):
        axis.text(i, max(row.Observed_pct, row.Null_mean_pct) + 2.2, f'p = {row.P_Holm:.4f}',
                  ha='center', va='bottom', fontsize=8, fontweight='bold' if row.P_Holm < .05 else 'normal')
    axis.set_xticks(x, [f'{c}\n{n}/{total}' for c, n, total in zip(data.index, data.Matches, data.Model_pairs)])
    axis.set_xlabel('Model DRF class')
    style_y(axis, 'Confirmed model classifications', 20, 86, percentage=True)
    axis.legend(loc='upper right', frameon=False, ncol=2, fontsize=8, title='Holm-adjusted p-values',
                title_fontsize=8, alignment='right')
    panel_title(axis, 'B', 'Experimental concordance of DRF classes')


def plot_confusion(axis, counts, fractions):
    cmap = LinearSegmentedColormap.from_list('teal', ['#f5fafb', '#15657b'])
    cmap.set_bad('#ebedf0')
    raster = axis.imshow(fractions, vmin=0, vmax=1, cmap=cmap, aspect='auto')
    for i, j in np.ndindex(counts.shape):
        value = counts.iat[i, j]
        fraction = fractions.iat[i, j]
        axis.text(j, i, str(value), ha='center', va='center', fontsize=9,
                  color='white' if fraction >= .58 else ('#24323c' if value else '#637480'))
    axis.set_xticks(np.arange(len(DRF_TYPES)), DRF_TYPES)
    axis.set_yticks(np.arange(len(DRF_TYPES)), DRF_TYPES)
    axis.tick_params(length=0)
    axis.tick_params(axis='x', labelsize=7.8)
    axis.set(xlabel='Model DRF class', ylabel='¹³C-MFA DRF class')
    for edge in (1.5, 5.5):
        axis.axhline(edge, color='#7d909b', lw=.8)
        axis.axvline(edge, color='#7d909b', lw=.8)
    axis.spines[:].set_visible(False)
    legend = axis.figure.colorbar(raster, ax=axis, fraction=.045, pad=.025, ticks=[0, .5, 1],
                                  format=PercentFormatter(1, decimals=0))
    legend.set_label('Share of ¹³C-MFA class')
    legend.outline.set_visible(False)
    panel_title(axis, 'C', 'DRF class confusion matrix')


def plot_discrepancies(axis, data):
    ticks = np.arange(len(DRF_TYPES))
    groups = [data.loc[data.Model_DRF_class.eq(c), 'D_r'] for c in DRF_TYPES]
    available = np.array([len(group) > 0 for group in groups])
    axis.boxplot([group for group in groups if len(group)], positions=ticks[available],
                 widths=.47, patch_artist=True, manage_ticks=False,
                 boxprops={'facecolor': MODEL_COLOR, 'edgecolor': MODEL_COLOR, 'alpha': .85},
                 medianprops={'color': 'white', 'linewidth': 1.4},
                 whiskerprops={'color': MODEL_COLOR}, capprops={'color': MODEL_COLOR},
                 flierprops={'marker': '.', 'markeredgecolor': MODEL_COLOR, 'markersize': 4})
    for i, group in enumerate(groups):
        if group.nunique() == 1:
            axis.scatter(i, group.iloc[0], s=10, color=MODEL_COLOR, zorder=4, clip_on=False)
    axis.set_xticks(ticks, [f'{c}\nn = {len(group)}' for c, group in zip(DRF_TYPES, groups)])
    axis.set_xlim(-.55, len(ticks) - .45)
    axis.set_xlabel('Model DRF class')
    style_y(axis, 'Absolute DRF score difference', .5, 2)
    panel_title(axis, 'D', 'Quantitative discrepancy of discordant DRF assignments')


def compute_panels(output):
    saved = pd.read_csv(OUT / 'reaction_level.csv', float_precision='round_trip')
    panel = saved.loc[saved.Status.eq('paired')].copy()
    audit = pd.read_csv(OUT / 'background_audit.csv', float_precision='round_trip')
    fluxes = pd.read_csv(SOURCE / 'mfa_changes.csv', float_precision='round_trip')
    a = coverage(panel, audit)
    c = pd.crosstab(panel.MFA_DRF_class, panel.Model_DRF_class).reindex(
        index=DRF_TYPES, columns=DRF_TYPES, fill_value=0,
    )
    b = concordance(panel, c)
    fractions = c.div(c.sum(axis=1).replace(0, np.nan), axis=0)
    d = discrepancies(panel, fluxes)
    c_table = c.stack().rename('Pairs').to_frame()
    c_table['MFA_class_pairs'] = c.sum(axis=1).reindex(c_table.index, level=0)
    c_table['Row_fraction'] = fractions.stack().reindex(c_table.index)

    output.mkdir(parents=True, exist_ok=True)
    for stem, data in (
        ('panel_a_coverage', a), ('panel_b_concordance', b),
        ('panel_c_confusion', c_table), ('panel_d_discrepancies', d),
    ):
        data.to_csv(output / f'{stem}.csv', index=data is not d, na_rep='NA', float_format='%.12g')

    d.to_csv(output / 'panel_d_plot.csv', columns=['Model_DRF_class', 'D_r'], index=False, float_format='%.12g')
    return a, b, c, fractions, d


def load_panels():
    coverage_table = pd.read_csv(OUT / 'panel_a_coverage.csv', index_col='DRF_class')
    concordance_table = pd.read_csv(OUT / 'panel_b_concordance.csv', index_col='Model_DRF_class')
    confusion = pd.read_csv(OUT / 'panel_c_confusion.csv')
    counts = confusion.pivot(index='MFA_DRF_class', columns='Model_DRF_class', values='Pairs')
    counts = counts.reindex(index=DRF_TYPES, columns=DRF_TYPES)
    fractions = counts.div(counts.sum(axis=1).replace(0, np.nan), axis=0)
    differences = pd.read_csv(OUT / 'panel_d_plot.csv')
    return coverage_table, concordance_table, counts, fractions, differences


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    parser.add_argument('--from-tables', action='store_true',
                        help='Redraw the figure from the published H1 tables without study inputs.')
    args = parser.parse_args()
    a, b, c, fractions, d = load_panels() if args.from_tables else compute_panels(args.output)

    plt.rcParams.update({
        'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.titlesize': 11,
        'axes.labelsize': 9, 'axes.edgecolor': '#7d909b', 'pdf.fonttype': 42,
    })
    figure, axes = plt.subplots(2, 2, figsize=(14.5, 9.2), layout='constrained')
    figure.get_layout_engine().set(h_pad=.12, w_pad=.12, hspace=.1, wspace=.08)
    figure.suptitle('Hypothesis test 1  |  DRF experimental concordance',
                    fontsize=16, fontweight='bold')
    plot_coverage(axes[0, 0], a)
    plot_concordance(axes[0, 1], b)
    plot_confusion(axes[1, 0], c, fractions)
    plot_discrepancies(axes[1, 1], d)
    figure_dir = args.output / 'figures'
    figure_dir.mkdir(parents=True, exist_ok=True)
    stem = figure_dir / 'experimental_concordance'
    figure.savefig(stem.with_suffix('.png'), dpi=350)
    figure.savefig(stem.with_suffix('.pdf'), metadata={'CreationDate': None, 'ModDate': None})
    plt.close(figure)


if __name__ == '__main__':
    main()
