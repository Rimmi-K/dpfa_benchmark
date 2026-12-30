"""Combine the Gerosa and Ishii Spearman heatmaps on a single colour scale."""

import argparse
from pathlib import Path

import pandas as pd

from spearman import METHODS, OUT, REPORTER_TECHNICAL_NOTE, correlation_table, has_technical_reporter, heatmap, plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gerosa', type=Path, default=OUT / 'spearman_by_contrast.csv')
    parser.add_argument('--ishii', type=Path, default=OUT / 'ishii/spearman_by_contrast.csv')
    parser.add_argument('--output', type=Path, default=OUT / 'figures')
    args = parser.parse_args()
    gerosa, ishii = [pd.read_csv(path) for path in (args.gerosa, args.ishii)]
    tables = [correlation_table(tests) for tests in (gerosa, ishii)]
    figure, axes = plt.subplots(1, 2, figsize=(11.5, 4.3), layout='constrained',
                                width_ratios=[table.shape[1] for table in tables])
    figure.suptitle('Benchmark 3 · Linking metabolites on the common panel', fontweight='bold')
    for axis, title, table in zip(axes, ['Gerosa', 'Ishii'], tables):
        if table.isna().all().all():
            title += ' · fewer than 3 measurements per contrast'
        image = heatmap(figure, axis, table, title=title, limits=(-1, 1),
                        cmap='RdBu_r', decimals=2)
    axes[1].tick_params(labelleft=False)
    if has_technical_reporter(ishii):
        row = tables[1].index.get_loc(METHODS['Reporter Metabolites'])
        axes[1].text(-.018, row, '*', transform=axes[1].get_yaxis_transform(),
                     ha='right', va='center', fontsize=10)
        figure.supxlabel(REPORTER_TECHNICAL_NOTE, fontsize=8, fontweight='normal')
    figure.colorbar(image, ax=axes, orientation='horizontal', shrink=.62, pad=.17,
                    label='Spearman ρ · dash indicates unavailable correlation')
    args.output.mkdir(parents=True, exist_ok=True)
    figure.savefig(args.output / 'spearman_gerosa_ishii.pdf',
                   metadata={'CreationDate': None, 'ModDate': None})
    figure.savefig(args.output / 'spearman_gerosa_ishii.png', dpi=180)
    plt.close(figure)


if __name__ == '__main__':
    main()
