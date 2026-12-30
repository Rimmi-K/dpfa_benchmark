"""Render both H3B study panels on common scales."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter
import numpy as np

COLORS = ('#218877', '#8492a2')
CAPTION = """Exploratory comparison of {first} and {second} among measured compounds.
A. Fraction with at least a twofold concentration change in either direction.
Labels give counts over group size. One-sided Fisher exact tests.
B. Absolute log2 fold changes. Each dot represents one compound per contrast.
Boxes show quartiles and medians with 1.5 IQR whiskers for groups of at least
four compounds. Smaller groups show individual measurements only.
One-sided exact Mann–Whitney tests assess larger changes among {first}.
BH adjustment is applied separately by study and test, and by threshold for
Fisher tests (seven Gerosa and five planned Ishii contrasts). The rpe contrast
was excluded because of unresolved assay series 1* versus 1. Ishii results
are exploratory given the small groups and condition-matched RF.
"""


def export(out, tests, fisher, panel, flag):
    labels = ("Linking", "Other candidates") if flag == "Linking" else ("Candidate", "Other metabolites")
    stem = flag.lower() + "_gerosa_ishii"
    tests = tests.rename(columns={"N_" + flag: "N_group"})
    fisher = fisher.rename(columns={"P_" + flag: "P_group"})
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'final_comparison'))
    from supplementary import Book, read
    figures = out / 'figures'
    figures.mkdir(exist_ok=True)
    plt.rcParams.update({'font.size': 10, 'pdf.fonttype': 42, 'svg.fonttype': 'none',
                         'svg.hashsalt': 'candidate', 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.spines.left': False,
                         'axes.edgecolor': '#a1aab2', 'xtick.major.size': 0, 'ytick.major.size': 0})
    fig, axes = plt.subplots(2, 2, figsize=(16, 8.6), width_ratios=[7, 4], sharey='row')
    fig.subplots_adjust(left=.065, right=.985, bottom=.125, top=.86, wspace=.045, hspace=.31)
    fig.legend(handles=[Patch(color=c, label=l) for c, l in zip(COLORS, labels)],
               loc='upper center', ncol=2, frameon=False, fontsize=12)
    rng = np.random.default_rng(42)
    for col, (study, ref) in enumerate([('Gerosa', 'glucose'), ('Ishii', 'RF')]):
        a, b = axes[:, col]
        a.set_title(f'{study}   /   relative to {ref}', loc='left', fontsize=13,
                    color='#233849', fontweight='bold', pad=12)
        rows = tests[(tests.Dataset == study) & tests.Test3B_available]
        labels_a, labels_b = [], []
        for i, row in enumerate(rows.itertuples()):
            name = row.Contrast.split('_vs_')[0].replace('WT_0_7', 'WT 0.7')
            f = fisher[(fisher.Dataset == study) & (fisher.Contrast == row.Contrast)
                       & (fisher.Threshold == 2)].iloc[0]
            labels_a.append(f'{name}\n$q$ = {f.BH_q:.3f}' if np.isfinite(f.BH_q) else name + '\nNot tested')
            labels_b.append(f'{name}\n$q$ = {row.BH_q:.3f}' if np.isfinite(row.BH_q) else name + '\nNot tested')
            group = panel[(panel.Dataset == study) & (panel.Contrast == row.Contrast)]
            for j, color in enumerate(COLORS):
                x = i + (-.19 if j == 0 else .19)
                values = group.loc[group[flag].eq(j == 0), 'M'].to_numpy()
                n = len(values)
                k = int(f.a if j == 0 else f.c)
                assert n == (row.N_group if j == 0 else row.N_other)
                assert (values >= 1).sum() == k
                if not n:
                    a.text(x, .025, "n=0", ha="center", fontsize=9)
                    continue
                a.bar(x, k/n, width=.33, color=color)
                a.text(x, k/n+.025, f'{k}/{n}', ha='center', fontsize=9)
                if n >= 4:
                    line = dict(color=color, lw=1.35)
                    b.boxplot(values, positions=[x], widths=.30, patch_artist=True,
                              showfliers=False, manage_ticks=False, capprops=line,
                              whiskerprops=line, boxprops=dict(facecolor=color+'35', **line),
                              medianprops=dict(color=color, lw=2.6))
                jitter = rng.uniform(-.095, .095, n) if n >= 4 else np.zeros(n)
                b.scatter(x+jitter, values, s=29, c=color, edgecolors='white', lw=.7, zorder=4)
                b.text(x, 5.72, f'n={n}', color=color, ha='center', fontsize=9)
        for ax, tick_labels in [(a, labels_a), (b, labels_b)]:
            ax.set_axisbelow(True)
            ax.grid(axis='y', color='#e5ebee')
            ax.set_xlim(-.5, len(rows)-.5)
            ax.set_xticks(range(len(rows)), tick_labels)
            ax.tick_params(axis='x', pad=8)
        a.set_ylim(0, 1.14)
        a.set_yticks(np.arange(0, 1.01, .2))
        a.yaxis.set_major_formatter(PercentFormatter(1))
        b.set_ylim(-.08, 6)
        b.set_yticks(range(6))
    axes[0, 0].set_ylabel('Fraction with F ≥ 2', labelpad=10, fontsize=12)
    axes[1, 0].set_ylabel('Absolute concentration change  |log₂FC|', labelpad=10, fontsize=11)
    for ax, letter in zip(axes[:, 0], 'AB'):
        ax.text(-.09, 1.05, letter, transform=ax.transAxes, fontsize=15, fontweight='bold')
    fig.text(.065, .025, 'BH-adjusted q values • A  Fisher’s exact test     B  Mann–Whitney U test'
             '     |     Ishii: rpe excluded due to unmatched assay series. Groups with n < 4 show individual points only.',
             color='#41546a', fontsize=10)
    for ext in ['png', 'svg', 'pdf']:
        fig.savefig(figures / f'{stem}.{ext}', dpi=300)
    plt.close(fig)
    (figures / f'{stem}_caption.txt').write_text(CAPTION.format(first=labels[0], second=labels[1]))
    book = Book(out / 'supplementary.xlsx')
    summary = tests[['Dataset', 'Contrast', 'Test3B_available', 'N_group', 'N_other', 'Theta', 'BH_q']].merge(
        fisher.loc[fisher.Threshold.eq(2), ['Dataset', 'Contrast', 'P_group', 'P_other', 'BH_q']],
        on=['Dataset', 'Contrast'], how='left', suffixes=('_MW', '_Fisher_2x'), validate='one_to_one')
    book.table('Summary', summary)
    book.table('Mann-Whitney', read(out / 'continuous.csv'))
    book.table('Fisher', read(out / 'fisher.csv'))
    book.table('Compounds', read(out / 'measured.csv'))
    book.finish([('Groups', ' vs '.join(labels)),
                 ('Fisher', 'a and b count the first group at or above and below the threshold. c and d count the second group.'),
                 ('Continuous', 'M = absolute log2 fold change. Empty groups are not tested.'),
                 ('Correction', 'Separate BH families per study and threshold or rank test. Seven Gerosa and five planned Ishii contrasts.'),
                 ('Ishii', 'rpe measurements are retained for audit only. Analytical series 1* and 1 could not be matched.')])
    book.proof()
