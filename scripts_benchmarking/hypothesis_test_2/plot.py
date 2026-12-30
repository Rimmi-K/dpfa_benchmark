"""Plot saved numerical results only; edit this file for figure styling."""
from pathlib import Path
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/dpfa-layout-plots')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results_benchmarking/h2'
def plot():
    d = pd.read_csv(OUT / 'scenarios.csv')
    ora = pd.read_csv(OUT / 'drf_ora_scenarios.csv')
    targets = pd.read_csv(OUT / 'scenario_d_targets.csv')
    targets = targets[targets.exchange_constraints.eq('Scenario A')]
    v1_colors = {0.25: '#CC79A7', 0.50: '#D55E00', 0.75: '#666666'}
    v1 = ora[ora.method.eq('DRF v1 + ORA') & ora.threshold.isin(v1_colors)]
    assert len(d) == 15 and not d.duplicated(['k', 'variant']).any()
    assert len(v1) == 45 and not v1.duplicated(['k', 'variant', 'threshold']).any()
    scenario_d = targets[['k', 'method', 'threshold', 'n_selected_pathways']].drop_duplicates()
    assert len(scenario_d) == 20
    rdpfa_d = scenario_d[scenario_d.method.eq('r-DPFA')]
    d_counts = rdpfa_d.set_index('k').n_selected_pathways
    plot_counts = pd.concat([d.loc[d.variant.eq('exact'), ['k', 'variant', 'called: r-DPFA']],
                             d_counts.rename('called: r-DPFA').reset_index().assign(variant='scenario_d')],
                            ignore_index=True)
    v1_counts = pd.concat([v1[v1.variant.eq('exact')],
                           scenario_d[scenario_d.method.eq('DPFA v1 + ORA')].assign(variant='scenario_d')],
                          ignore_index=True)
    variants = [('exact', 'A  Uniform scaling\nATPM scaled with k'),
                ('scenario_d', 'B  Controlled G6P branch rerouting\nScenario A with PGI capped at 20% of scaled control')]
    ymax = max(plot_counts['called: r-DPFA'].max(), v1_counts.n_selected_pathways.max()) + 1.25
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.7), sharey=True)
    for ax, (variant, title) in zip(axes, variants):
        t = plot_counts[plot_counts.variant.eq(variant)].sort_values('k')
        assert len(t) == 5
        x = np.arange(len(t))
        series_v1 = v1_counts[v1_counts.variant.eq(variant)].set_index(['threshold', 'k']).n_selected_pathways
        pathway_series = [(t['called: r-DPFA'], r'r-DPFA ($Y_{dev}\geq1$)', '#0072B2')]
        pathway_series.extend((series_v1.loc[threshold].loc[t.k], f'DPFA v1 + ORA ({threshold:.0%})', color)
                              for threshold, color in v1_colors.items())
        for offset, (counts, label, color) in enumerate(pathway_series):
            positions = x + (offset-1.5)*.19
            bars = ax.bar(positions, counts, width=.165, color=color, label=label)
            zeros = positions[counts.eq(0)]
            ax.plot(zeros, np.zeros_like(zeros), linestyle='none', marker='_',
                    color=color, clip_on=False, zorder=5)
            ax.bar_label(bars, labels=[str(n) if n else '' for n in counts], fontsize=8, padding=2)
        ax.set_xticks(x, [f'{k:g}' for k in t.k])
        ax.set_xlabel('Scaling factor k')
        ax.set_title(title, loc='left', fontsize=11, pad=13)
        ax.set_ylim(0, ymax)
        ax.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
        ax.spines[['top', 'right']].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis='y', color='.92')
    exact = d[d.variant.eq('exact')]
    assert (exact['called: r-DPFA'] == 0).all() and (exact['called: ORA'] == 0).all()
    assert np.allclose(exact.C_tilde, exact.C_tilde_expected)
    axes[0].set_ylabel('Number of selected pathways')
    handles, labels = axes[0].get_legend_handles_labels()
    fig.suptitle('Hypothesis Test 2 — Global flux rescaling and local rerouting', fontweight="bold")
    fig.legend(handles, labels, loc='lower center',
               bbox_to_anchor=(.5, .105), ncol=4, frameon=False, fontsize=10)
    rdpfa_targets = targets[targets.method.eq('r-DPFA')]
    ranks = rdpfa_targets.pivot(index='k', columns='pathway_id', values='rank')
    assert rdpfa_targets.selected.all() and ranks.nunique().eq(1).all()
    ora_targets = targets[targets.method.eq('DPFA v1 + ORA') & targets.selected]
    assert ora_targets.pathway_id.eq('map00030').all()
    calls = ', '.join(f'k = {k:g} ({"/".join(f"{v:.0%}" for v in group.threshold.sort_values())})'
                      for k, group in ora_targets.groupby('k'))
    fig.text(.5, .047,
             f'B  r-DPFA ranks map00030 #{ranks["map00030"].iloc[0]:.0f} and '
             f'map00010 #{ranks["map00010"].iloc[0]:.0f} at every k.\n'
             f'DPFA v1 + ORA selects map00030 at {calls}.',
             ha='center', va='center', fontsize=9)
    fig.subplots_adjust(left=.08, right=.985, bottom=.27, top=.76, wspace=.13)
    (OUT/'figures').mkdir(exist_ok=True)
    for ext in ['png','svg','pdf']:
        fig.savefig(OUT/'figures'/f'uniform_rescaling.{ext}',dpi=350)
    plt.close(fig)
    d.to_csv(OUT / 'plotting_data.csv', index=False, float_format='%.17g')
if __name__=='__main__':plot()
