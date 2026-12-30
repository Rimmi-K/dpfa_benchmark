"""Render Benchmark Test 2 heatmaps and frequency-filtered MAP."""
import os
from pathlib import Path

os.environ.setdefault('MPLCONFIGDIR', '/tmp/dpfa-benchmark-test-2-mpl')
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from core import FREQUENCY_THRESHOLD, GS_NATIVE, GS_ORA, frequency_comparison

DATASETS = ('Gerosa', 'Ishii')
KEY = ['dataset', 'contrast', 'method']
BLUE = '#174a78'
GREY = '#64748b'
GS_LABELS = {GS_NATIVE: 'GS-DFA (native pmf)', GS_ORA: 'GS-DFA (upper-tail ORA)'}


def read(path):
    return pd.read_csv(path, float_precision='round_trip')


def literature_data(results):
    """Assemble Figure 6 data from the Inclusive benchmark and saved GS-DFA control."""
    root = results / 'inclusive'
    controls = results / 'controls'
    metrics = read(root / 'per_contrast.csv')
    macro = read(root / 'dataset_summary.csv')
    contrast_key = KEY[:2]
    saved_ap = read(controls / 'per_contrast.csv').query("reference == 'Inclusive' and method == @GS_ORA")
    saved_map = read(controls / 'map_comparison.csv').query("reference == 'Inclusive' and method == @GS_ORA")
    native = metrics.loc[metrics.method.eq(GS_NATIVE)].set_index(contrast_key)
    if len(native) != 12 or len(saved_ap) != 12 or set(saved_ap.set_index(contrast_key).index) != set(native.index):
        raise ValueError('The GS-DFA control must cover all 12 Inclusive contrasts')
    revised = saved_ap[KEY + ['AP_full', 'AP_selected', 'n_selected']].join(
        native[['r']], on=contrast_key, validate='one_to_one')
    baseline = saved_ap.set_index(contrast_key).AP_full_baseline
    np.testing.assert_allclose(baseline, native.AP_full.reindex(baseline.index), rtol=0, atol=1e-14)
    revised_macro = saved_map[['dataset', 'method', 'MAP_full', 'MAP_selected', 'n_AP_full']]
    ap_means = revised.groupby('dataset')[['AP_full', 'AP_selected']].mean()
    np.testing.assert_allclose(
        ap_means, revised_macro.set_index('dataset').loc[ap_means.index, ['MAP_full', 'MAP_selected']],
        rtol=0, atol=1e-14)

    reference = read(root / 'reference.csv')
    ranks = read(controls / 'rankings.csv').query('method == @GS_ORA')
    detail, comparison = frequency_comparison(ranks, reference)
    np.testing.assert_allclose(detail.set_index(KEY).AP_full.sort_index(),
                               revised.set_index(KEY).AP_full.sort_index(), rtol=0, atol=1e-14)
    return (pd.concat([metrics, revised]), pd.concat([macro, revised_macro]),
            pd.concat([read(results / 'frequency_filtered/dataset_summary.csv'), comparison]))


def method_ticks(ax, methods, labels, show):
    ax.set_yticks(range(len(methods)), [labels[method] for method in methods] if show else [])
    ax.tick_params(axis='y', length=0, pad=8)
    for method, tick in zip(methods, ax.get_yticklabels()):
        if method == 'DPFA':
            tick.set_fontweight('bold')


def heatmap(ax, scores, macro, metric, methods, labels, cmap, show_methods, *, map_decimals=2):
    ap = scores.pivot(index='method', columns='contrast', values=f'AP_{metric}').reindex(methods)
    ap['MAP'] = macro[f'MAP_{metric}'].reindex(methods)
    values = ap.to_numpy()
    image = ax.imshow(values, aspect='auto', cmap=cmap, vmin=0, vmax=1)

    conditions = [contrast.split('_vs_')[0].replace('WT_0_7', 'WT 0.7') for contrast in ap.columns]
    conditions = [rf'$\Delta\mathit{{{condition}}}$' if condition in ('pgi', 'pgm', 'rpe', 'zwf')
                  else condition for condition in conditions]
    ax.set_xticks(range(len(conditions)), conditions)
    ax.xaxis.tick_top()
    ax.tick_params(axis='x', which='major', length=0, pad=6, labelsize=8.5)
    ax.get_xticklabels()[-1].set_fontweight('bold')
    method_ticks(ax, methods, labels, show_methods)

    ax.set_xticks(np.arange(len(conditions) - 1) + .5, minor=True)
    ax.set_yticks(np.arange(len(methods) - 1) + .5, minor=True)
    ax.grid(which='minor', color='white', linewidth=1)
    ax.tick_params(which='minor', bottom=False, top=False, left=False)
    ax.axvline(len(conditions) - 1.5, color=GREY, linewidth=1.2)
    ax.spines[:].set_visible(False)

    for (row, col), value in np.ndenumerate(values):
        missing = np.isnan(value)
        is_map = col == len(conditions) - 1
        decimals = map_decimals if is_map else 2
        ax.text(col, row, 'N/A' if missing else f'{value:.{decimals}f}', ha='center', va='center',
                color=GREY if missing else 'white' if value >= .67 else '#102033',
                fontweight='bold' if is_map else 'normal')
    return image


def dumbbell(ax, comparison, methods, labels, show_methods):
    full = comparison.MAP_full.reindex(methods)
    filtered = comparison.MAP_filtered.reindex(methods)
    rows = np.arange(len(methods))
    ax.hlines(rows, filtered, full, color='#9eabb8', linewidth=1.8, zorder=2)
    # The larger hollow marker stays visible when both scores coincide.
    ax.scatter(filtered, rows, s=87, facecolor='white', edgecolor=GREY, linewidth=1.4, zorder=3)
    ax.scatter(full, rows, s=29, color=BLUE, zorder=4)
    ax.set(xlim=(-.035, 1.035), ylim=(len(methods) - .5, -.5),
           xticks=np.linspace(0, 1, 6), xlabel='Mean average precision')
    method_ticks(ax, methods, labels, show_methods)
    ax.grid(axis='x', color='#e5ebf1')
    ax.set_axisbelow(True)
    ax.spines[['top', 'left', 'right']].set_visible(False)
    ax.spines['bottom'].set_color('#c5cfd9')
    ax.tick_params(axis='x', length=3, color=GREY)


def plot(directory, reference, metrics, macro, frequency_map, labels, *, literature=False):
    metrics = metrics.loc[metrics.method.isin(labels)]
    filtered = frequency_map is None
    sort_column = 'AP_filtered' if filtered else 'AP_full'
    order = metrics.groupby('method')[sort_column].mean().reindex(labels).sort_values(
        ascending=False, kind='stable')
    methods = order.index.tolist()
    macro = macro.set_index(['dataset', 'method'])
    if frequency_map is not None:
        frequency_map = frequency_map.set_index(['dataset', 'method'], verify_integrity=True)
    shown = metrics.groupby('dataset').contrast.nunique()
    cmap = matplotlib.colormaps['Blues'].with_extremes(bad='#eceff2')

    title = 'Benchmark Test 2 Literature-curated reference set'
    basename = 'benchmark2_literature' if literature else reference.lower()
    panels = [('full', 'A   Full-ranking AP', basename)]
    if filtered:
        panels = [('filtered', 'Frequency-filtered AP', 'frequency_filtered')]
    elif not literature:
        panels.append(('selected', 'Selected-pathway AP', f'{basename}_additional'))
    directory.mkdir(parents=True, exist_ok=True)
    with plt.rc_context({'font.size': 10, 'pdf.fonttype': 42, 'svg.fonttype': 'none'}):
        for metric, panel_title, filename in panels:
            paired = metric == 'full' and frequency_map is not None
            fig = plt.figure(figsize=(13, 6.8 if literature else 6.2 if paired else 3.5))
            grid = fig.add_gridspec(2 if paired else 1, 3, left=.195 if literature else .175, right=.953,
                                   top=.85 if paired else .72, bottom=.155 if paired else .12,
                                   wspace=.12, hspace=.55,
                                   width_ratios=[*(shown[ds] + 1 for ds in DATASETS), .25])
            for col, dataset in enumerate(DATASETS):
                ax = fig.add_subplot(grid[0, col])
                dataset_macro = macro.xs(dataset)
                image = heatmap(ax, metrics.loc[metrics.dataset.eq(dataset)],
                                dataset_macro, metric, methods, labels, cmap, col == 0,
                                map_decimals=3 if literature else 2)
                control = 'Glucose' if dataset == 'Gerosa' else 'RF'
                ax.text(.5, 1.20, f'{dataset} · vs {control}', transform=ax.transAxes,
                        ha='center', va='bottom', fontweight='bold', color=BLUE)
                if col == 0:
                    ax.text(0, 1.32, panel_title, transform=ax.transAxes,
                            ha='left', va='bottom', fontsize=13, fontweight='bold')

                if paired:
                    ax = fig.add_subplot(grid[1, col])
                    comparison = frequency_map.xs(dataset)
                    n = comparison.n_contrasts.unique().item()
                    dumbbell(ax, comparison, methods, labels, col == 0)
                    ax.text(.5, 1.04, f'{dataset} (n = {n})', transform=ax.transAxes,
                            ha='center', va='bottom', fontweight='bold', color=BLUE)
                    if col == 0:
                        ax.text(0, 1.19, 'B   Effect of reference pathway frequency filtering', transform=ax.transAxes,
                                ha='left', va='bottom', fontsize=13, fontweight='bold')

            colorbar = fig.colorbar(image, cax=fig.add_subplot(grid[0, 2]),
                                    ticks=np.linspace(0, 1, 6), label='AP / MAP')
            colorbar.outline.set_visible(False)

            if paired:
                handles = [
                    Line2D([], [], linestyle='none', marker='o', markerfacecolor=BLUE,
                           markeredgecolor=BLUE, markersize=6, label='Full-reference MAP'),
                    Line2D([], [], linestyle='none', marker='o', markerfacecolor='white',
                           markeredgecolor=GREY, markersize=8, label='Frequency-filtered MAP'),
                ]
                fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.56, .012),
                           ncol=2, frameon=False)
            for ext in ('png', 'svg', 'pdf'):
                fig.savefig(directory / f'{filename}.{ext}', dpi=300)
            plt.close(fig)

    heatmap_caption = (
        'Each MAP column is the mean of available AP values for that dataset. '
        'Rows are sorted by mean full-ranking AP over all evaluable contrasts in both datasets. '
        'Each AP uses all positives in the target reference as its denominator. '
    )
    if filtered:
        (directory / 'caption.txt').write_text(
            f'{title}. Frequency-filtered AP. Each reference pathway found in at least {FREQUENCY_THRESHOLD} '
            'other Gerosa or Ishii contrasts is removed from the reference and ranking for this contrast. '
            f'{heatmap_caption}N/A indicates an empty filtered reference.\n', encoding='utf-8')
        return
    gs_caption = (
        'GS-DFA (native pmf) uses the authors’ hypergeometric point mass. '
        'GS-DFA (upper-tail ORA) uses the one-sided probability of at least as many hits '
        'with the same reaction calls. '
    ) if literature else ''
    comparison_caption = ''
    if frequency_map is not None:
        comparison_caption = (
            f' Panel B removes each reference pathway found in at least {FREQUENCY_THRESHOLD} other contrasts '
            'across Gerosa and Ishii from both the reference and the ranking. Full-reference and '
            'frequency-filtered MAP use the same contrasts with nonempty filtered references. '
            'Concentric markers indicate coincident or very close scores.')
    caption_file = 'benchmark2_literature_caption.txt' if literature else 'caption.txt'
    (directory / caption_file).write_text(
        f'{title}. {reference} reference. Panel A shows full-ranking average precision (AP) '
        f'against the matching reference. {heatmap_caption}'
        'DPFA v1 + ORA uses the 20% threshold and ranks by raw p-value. '
        f'{gs_caption}'
        f'N/A indicates an empty reference.{comparison_caption}\n',
        encoding='utf-8',
    )
    if literature:
        return
    (directory / 'caption_additional.txt').write_text(
        f'{title}. {reference} reference. Additional figure showing selected-pathway average '
        f'precision (AP) against the matching reference. {heatmap_caption}'
        'DPFA v1 + ORA uses the 20% threshold and selects pathways at BH q < 0.05 with at least '
        'one hit. Other methods use saved native calls or external Top-10 for pathway size. '
        'Boundary ties use expected AP over equally likely tie orders. '
        'N/A indicates an empty reference or unavailable pathway selection.\n',
        encoding='utf-8',
    )


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('results', type=Path, help='Benchmark Test 2 directory with saved CSV files')
    parser.add_argument('--literature-output', type=Path,
                        help='Render Figure 6 with both GS-DFA variants to this directory')
    args = parser.parse_args()
    methods = read(args.results / 'methods.csv')
    labels = methods.loc[methods.selection_kind.ne('unavailable')].set_index('method').label.to_dict()
    if args.literature_output:
        plot(args.literature_output, 'Inclusive', *literature_data(args.results),
             labels | GS_LABELS, literature=True)
    else:
        root = args.results / 'inclusive'
        filtered = args.results / 'frequency_filtered'
        comparison = read(filtered / 'dataset_summary.csv')
        plot(root / 'figures', 'Inclusive', read(root / 'per_contrast.csv'),
             read(root / 'dataset_summary.csv'), comparison, labels)
        plot(filtered / 'figures', 'Frequency-filtered', read(filtered / 'per_contrast.csv'),
             comparison, None, labels)
