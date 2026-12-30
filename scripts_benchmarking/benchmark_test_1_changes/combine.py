"""Combine the saved state and comparison evaluations for the Benchmark Test 1 figure."""
import os
import sys
from pathlib import Path

os.environ.setdefault('MPLCONFIGDIR', '/tmp/dpfa-axis1-mpl')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from relative_error_shift import BASE, calculate

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'final_comparison'))
from supplementary import Book, read, slug

METHODS = {
    'DPFA (Cr)': '#0072B2',
    'ΔFBA': '#E69F00',
    'GS-DFA': '#009E73',
    'Raw flux difference (Δv)': '#CC79A7',
    'Log₂ fold change': '#D55E00',
    'tINIT+pFBA state flux': '#666666',
}


def label_coordinates(comparison):
    labels = comparison.metric.map({
        'Cr':'DPFA (Cr)', 'FC':'GS-DFA', 'delta_v':'Raw flux difference (Δv)',
        'log2FC':'Log₂ fold change',
    })
    return comparison.assign(display=labels.mask(comparison.method.eq('DeltaFBA'), 'ΔFBA'))


def plot(comparison, contributions, figures):
    from matplotlib.patches import Patch
    from matplotlib.ticker import MultipleLocator

    comparative = list(METHODS)[:-1]
    box_methods = [method for method in comparative if method != 'ΔFBA']
    fig, axes = plt.subplots(2, 2, figsize=(13, 7.3), sharey='row',
                            width_ratios=[7, 5], layout='constrained')
    for column, dataset in enumerate(['Gerosa', 'Ishii']):
        data = comparison[comparison.dataset.eq(dataset)]
        ranks = data.loc[data.display.notna()].pivot(index='contrast', columns='display',
                                                    values='Spearman_rho')
        positions = np.arange(len(ranks))
        panel = contributions[contributions.dataset.eq(dataset)]
        ax = axes[0, column]
        for x, contrast in enumerate(ranks.index):
            for offset, method in enumerate(comparative):
                if method not in box_methods:
                    continue
                values = panel.loc[panel.contrast.eq(contrast) & panel.display.eq(method),
                                   'delta_r'].to_numpy()
                center = x + (offset-2)*.15
                color = METHODS[method]
                ax.boxplot(values, positions=[center], widths=.12, whis=1.5, showfliers=False,
                           manage_ticks=False, patch_artist=True,
                           boxprops={'facecolor': color},
                           medianprops={'color': '#222222', 'linewidth': 1.2})
        ax.set_xticks(positions, [])
        ax.set_title(dataset, fontweight='bold')
        ax.tick_params(axis='x', length=0)

        ax = axes[1, column]
        width = .15
        for offset, method in enumerate(comparative):
            bars = ax.bar(positions + (offset-2)*width, ranks[method],
                          width=.14, color=METHODS[method])
            ax.bar_label(bars, fmt='%.2f', padding=2, rotation=90, fontsize=7)
        ax.axhline(0, color='.85', linewidth=.7, zorder=0)
        ax.set_xticks(positions, [c.split('_vs_')[0].replace('WT_0_7','WT 0.7') for c in ranks.index],
                      rotation=32, ha='right')
        ax.set_ylim(-1.18, 1.18)
        for aligned in axes[:, column]:
            aligned.set_xlim(-.48, len(positions)-.52)
    axes[0, 0].yaxis.set_major_locator(MultipleLocator(.1))
    for ax in axes[0]:
        lower, upper = ax.get_ylim()
        for tick in ax.get_yticks():
            if lower <= tick <= upper and not np.isclose(tick, 0):
                ax.axhline(tick, color='.45', linestyle='--', alpha=.28,
                           linewidth=.65, zorder=0)
        ax.axhline(0, color='.35', linestyle='-', alpha=.55, linewidth=.9, zorder=0)
    axes[0, 0].set_ylabel('A   Reaction-level contributions\nto ΔNAE', fontweight='bold')
    axes[1, 0].set_ylabel('B   Spearman ρ', fontweight='bold')
    for ax in axes.flat:
        ax.spines[['top','right']].set_visible(False)
    handles = [Patch(color=METHODS[name], label=name) for name in comparative]
    fig.legend(handles=handles, loc='outside lower center', ncol=3, frameon=False)
    for ext in ['pdf','svg','png']:
        fig.savefig(figures/f'main.{ext}', dpi=300)
    plt.close(fig)


def plot_deltafba_supplement():
    figures = BASE / 'b1' / 'figures'
    figures.mkdir(parents=True, exist_ok=True)
    with pd.ExcelFile(BASE / 'b1/changes' / 'supplementary.xlsx') as workbook:
        summary = workbook.parse('Summary')
        results = summary[summary.Method.eq('DeltaFBA') & summary['Metric name'].eq('delta_v')]
        fig, axes = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True,
                                 width_ratios=[7, 5], layout='constrained')
        for col, (dataset, rows) in enumerate(results.groupby('Dataset')):
            rows = rows.sort_values('Contrast')
            values = []
            for row in rows.itertuples(index=False):
                sheet = workbook.parse(slug(dataset, row.Contrast) + '_DeltaFBA_dv')
                included = sheet.loc[sheet.Included.eq(True), 'NAE contribution'].to_numpy()
                assert len(included) == row.N and np.isfinite(included).all()
                np.testing.assert_allclose(included.sum(), row.NAE, rtol=0, atol=1e-12)
                values.append(included)
            positions = np.arange(len(rows))
            color = METHODS['ΔFBA']
            axes[col].boxplot(values, positions=positions, widths=.5, whis=1.5,
                                 patch_artist=True, boxprops={'facecolor': color},
                                 medianprops={'color': '#222222'},
                                 flierprops={'markersize': 3, 'markeredgecolor': color})
            axes[col].set_title(dataset, fontweight='bold')
            axes[col].set_xticks(positions, [
                contrast.split('_vs_')[0].replace('WT_0_7','WT 0.7') for contrast in rows.Contrast
            ], rotation=32, ha='right')
        axes[0].set_ylabel('Reaction contribution\nto comparative NAE')
        for ax in axes.flat:
            ax.spines[['top','right']].set_visible(False)
        fig.suptitle('ΔFBA comparative NAE in the native Δv coordinate')
        for ext in ['pdf','svg','png']:
            fig.savefig(figures / f'deltafba_comparative_nae.{ext}', dpi=300)
        plt.close(fig)
    (figures / 'deltafba_comparative_nae_caption.txt').write_text(
        'ΔFBA comparative NAE in the native Δv coordinate. '
        'Reaction-level contributions by contrast on the evaluated reaction panel. '
        'Each contribution is the absolute error of predicted Δv divided by the sum of absolute '
        'MFA Δv values across the panel. Boxes show medians and quartiles, whiskers extend to '
        'the most extreme observations within 1.5 IQR, and circles mark values beyond the whiskers. '
        'ΔNAE is undefined for the native ΔFBA output.\n', encoding='utf-8')


def latex(t):
 def esc(x):
  s='NA' if pd.isna(x) else f'{x:.6f}' if isinstance(x,(float,np.floating)) else str(x)
  for a,b in [('&',r'\&'),('%',r'\%'),('_',r'\_'),('#',r'\#')]:s=s.replace(a,b)
  return s
 return '\\begin{tabular}{'+'l'*len(t.columns)+'}\n\\toprule\n'+' & '.join(esc(x) for x in t.columns)+r' \\'+'\n\\midrule\n'+'\n'.join(' & '.join(esc(x) for x in row)+r' \\' for row in t.itertuples(index=False,name=None))+'\n\\bottomrule\n\\end{tabular}\n'
def export_overview(t,out,name):
 t.to_csv(out/(name+'.csv'),index=False,float_format='%.17g',na_rep='NA');(out/(name+'.tex')).write_text(latex(t))

def main():
    directory = BASE / 'b1'
    figures = directory / 'figures'
    figures.mkdir(parents=True, exist_ok=True)
    state_metrics = read(BASE / 'b1/states/state_flux_metrics.csv')
    native = read(BASE / 'b1/changes/metrics_by_contrast.csv')
    shifts, contributions = calculate(read_csv=read, include_contributions=True)
    contributions['contrast'] = contributions.contrast.str.replace(r'^(.+) -> (.+)$', r'\2_vs_\1', regex=True)
    contributions = label_coordinates(contributions)
    shifts['contrast'] = shifts.contrast.str.replace(r'^(.+) -> (.+)$', r'\2_vs_\1', regex=True)
    native = native.rename(columns={'Dataset':'dataset', 'Contrast':'contrast', 'Method':'method', 'Metric_name':'metric', 'N':'n'})
    native['contrast'] = native.contrast.str.replace(r'^(.+) -> (.+)$', r'\2_vs_\1', regex=True)
    native['metric'] = native.metric.replace({'FC_orientation_aligned':'FC'})
    keys = ['dataset','contrast','method','metric','n']
    comparison = shifts.merge(native[keys+['NAE','Spearman_rho']], on=keys, how='outer',
                             suffixes=('', '_saved'), validate='one_to_one')
    checked = comparison.method.isin(['DPFA','GS-DFA'])
    assert checked.sum() == 36
    for calculated, saved in [('NAE_comparative','NAE'), ('Spearman_rho','Spearman_rho_saved')]:
        np.testing.assert_allclose(comparison.loc[checked,calculated], comparison.loc[checked,saved])
    direct = comparison.method.eq('DeltaFBA')
    assert direct.sum() == 12
    comparison.loc[direct,'NAE_comparative'] = comparison.loc[direct,'NAE']
    comparison.loc[comparison.NAE.notna(),'Spearman_rho'] = comparison.Spearman_rho_saved
    comparison = comparison.drop(columns=['NAE','Spearman_rho_saved'])
    comparison = label_coordinates(comparison)
    state = state_metrics[state_metrics.Panel.eq('method_maximal')].copy()
    baseline = state.rename(columns={'Dataset':'dataset'}).assign(display='tINIT+pFBA state flux')
    observations = pd.concat([comparison[comparison.display.notna()], baseline], ignore_index=True)
    summary = observations.groupby(['dataset','display']).agg(
        median_delta_NAE=('delta_NAE','median'), n_delta_NAE=('delta_NAE','count'),
        median_Spearman=('Spearman_rho','median'), n_Spearman=('Spearman_rho','count')).reset_index()
    order = {label:i for i,label in enumerate(METHODS)}
    summary = summary.sort_values(['dataset','display'], key=lambda x: x.map(order) if x.name=='display' else x)
    summary.to_csv(directory/'summary.csv',index=False,na_rep='N/A')
    states_dir = BASE / 'b1/states'
    changes_dir = BASE / 'b1/changes'
    export_overview(pd.read_csv(states_dir/'descriptive_summary.csv'), states_dir, 'summary')
    comparison_summary = pd.read_csv(changes_dir/'native_and_derived_dataset_summary.csv')
    export_overview(comparison_summary[~comparison_summary.Metric_name.eq('Cr_adj')],
                    changes_dir, 'summary')


    plot(comparison, contributions, figures)

    book = Book(directory/'supplementary.xlsx')
    book.table('Summary',summary)
    book.table('Comparative results',comparison.drop(columns='display'))
    book.table('Reaction contributions',contributions.drop(columns='display'))
    book.table('Native metrics',native)
    book.table('State flux metrics',state_metrics)
    book.table('Paired baseline metrics',read(BASE / 'b1/changes/baseline_comparison.csv'))
    book.finish([
        ('Figure','Panel A shows reaction contributions within each contrast and method. Outliers are hidden for readability and retained in calculations and supplementary materials. Panel B shows Spearman correlations by contrast.'),
        ('ΔNAE','Comparative NAE minus pooled two-state input NAE on the same reaction panel. Each score is evaluated against its own MFA analogue.'),
        ('ΔFBA','State fluxes are unavailable for the saved native ΔFBA output. ΔNAE is therefore N/A.'),
        ('Reaction details','See supplementary.xlsx and supplementary.xlsx in the benchmark_test_1_states and benchmark_test_1_changes directories.'),
    ])
    book.proof()


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--deltafba-supplement', action='store_true', help='Render saved ΔFBA comparative NAE.')
    modes.add_argument('--plot-only', action='store_true', help='Render the saved Benchmark Test 1 workbook.')
    args = parser.parse_args()
    if args.deltafba_supplement:
        plot_deltafba_supplement()
    elif args.plot_only:
        directory = BASE / 'b1'
        workbook = directory / 'supplementary.xlsx'
        comparison = label_coordinates(pd.read_excel(workbook, sheet_name='Comparative results'))
        contributions = label_coordinates(pd.read_excel(workbook, sheet_name='Reaction contributions'))
        plot(comparison, contributions, directory / 'figures')
    else:
        main()
