"""Distributions across states of tINIT+pFBA accuracy against 13C-MFA."""
from pathlib import Path
import os

os.environ.setdefault('MPLCONFIGDIR', '/tmp/dpfa-axis1a-restored')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]


def main(output_dir=None):
    directory = Path(output_dir) if output_dir else ROOT / 'results_benchmarking/b1/states'
    metrics = pd.read_csv(directory / 'state_flux_metrics.csv').query("Panel == 'method_maximal'")
    fig, axes = plt.subplots(1, 3, figsize=(9, 4))
    for ax, metric, label in zip(axes, ['NAE', 'MAE', 'Spearman_rho'],
                                 ['NAE', 'MAE (mmol/gDW/h)', 'Spearman ρ']):
        for x, (dataset, group) in enumerate(metrics.groupby('Dataset'), 1):
            values = group[metric].dropna()
            ax.boxplot(values, positions=[x], widths=.46, whis=(0, 100))
            ax.scatter(x + np.linspace(-.08,.08,len(values)), values, s=22, color='#39749b', zorder=3)
        ax.set_xticks([1, 2], ['Gerosa', 'Ishii'])
        ax.set_ylabel(label)
        ax.spines[['top','right']].set_visible(False)
        if metric == 'NAE':
            ax.axhline(1, ls='--', color='.5', lw=.8)
    fig.tight_layout(rect=(0,.08,1,.95))
    (directory / 'figures').mkdir(exist_ok=True)
    for ext in ['png','svg','pdf']:
        fig.savefig(directory / 'figures' / f'error_distributions.{ext}', dpi=250)
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(13, 6), layout='constrained')
    for col, (ds, group) in enumerate(metrics.groupby('Dataset')):
        for row, metric in enumerate(['NAE', 'Spearman_rho']):
            ax = axes[row, col]
            ax.bar(group.Context, group[metric], color='#39749b')
            ax.set_xticks(range(len(group)), [f'{c}\nn={n}' for c,n in zip(group.Context, group.N)],
                          rotation=30, ha='right', fontsize=8)
            ax.set(title=ds, ylabel=metric)
            if metric == 'NAE':
                ax.axhline(1, color='.4', lw=.8, ls='--')
    for ext in ['png','svg','pdf']:
        fig.savefig(directory / 'figures' / f'main.{ext}', dpi=250)
    plt.close(fig)

    fig, axes = plt.subplots(2, 1, figsize=(10, 4), layout='constrained')
    for ax, (ds, group) in zip(axes, metrics.groupby('Dataset')):
        values = group.NAE.to_numpy()[None,:]
        im = ax.imshow(values, aspect='auto', cmap='Blues', vmin=0, vmax=metrics.NAE.max())
        for j,v in enumerate(values[0]):
            ax.text(j,0,f'{v:.2f}',ha='center',va='center',color='white' if v > .55*metrics.NAE.max() else 'black')
        ax.set_xticks(range(len(group)),group.Context)
        ax.set_yticks([0],[ds])
    fig.colorbar(im,ax=axes,label='NAE')
    for ext in ['png','svg','pdf']:
        fig.savefig(directory / 'figures' / f'nae_heatmap.{ext}', dpi=250)
    plt.close(fig)


if __name__ == '__main__':
    main()
