"""Test H1 agreement by permuting complete model profiles within coverage blocks."""

import argparse
import os
from pathlib import Path

os.environ.setdefault('MPLCONFIGDIR', '/tmp/dpfa-h1-matplotlib')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator, PercentFormatter


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'results_benchmarking/h1'
DEFAULT_PERMUTATIONS = 100_000
DEFAULT_SEED = 20261209
BATCH_SIZE = 10_000
SIGN_GUARD = 1e-6
CLASS_COLUMNS = ['MFA_DRF_class', 'Model_DRF_class']
JOINT_COLUMNS = ['MFA_label', 'Model_label']
SIGN_COLUMNS = ['MFA_adjusted_sign', 'Model_adjusted_sign']
METRICS = ['Class_agreement', 'Joint_agreement', 'Adjusted_direction_agreement']
METRIC_TITLES = ['DRF class', 'Class and direction', 'Adjusted direction']
NULL_COLOR = '#397ca5'
TAIL_COLOR = '#dd9652'
OBSERVED_COLOR = '#233746'


def prepare(table):
    data = table.loc[table.Status.eq('paired')].copy()
    if data.empty or data.duplicated(['Dataset', 'Indicator', 'Contrast']).any():
        raise ValueError('Expected one assessed row per dataset, indicator and contrast')
    if data[CLASS_COLUMNS].isna().any().any():
        raise ValueError('Assessed pairs require a DRF class from both sources')

    for source in ('MFA', 'Model'):
        data[f'{source}_label'] = (
            data[f'{source}_DRF_class'] + '/' + data[f'{source}_direction'].fillna('')
        )
        values = data[f'{source}_C_adj']
        data[f'{source}_adjusted_sign'] = np.sign(values.mask(values.abs().le(SIGN_GUARD), 0))

    flags = pd.DataFrame({
        'Class_agreement': data.MFA_DRF_class.eq(data.Model_DRF_class),
        'Joint_agreement': data.MFA_label.eq(data.Model_label),
    })
    if not flags.eq(data[flags.columns]).to_numpy().all():
        raise ValueError('Recomputed agreements differ from the H1 reaction table')
    return data


def build_blocks(data, label_pairs, keys):
    """Align MFA and model labels on the same contrast columns inside each block."""
    data = data.copy()
    inactive = None
    for pair in label_pairs:
        labels = pd.Index(pd.unique(data[pair].to_numpy().ravel()))
        if pair == CLASS_COLUMNS:
            inactive = labels.get_indexer(['Inactive'])[0]
        for field in pair:
            data[field] = labels.get_indexer(data[field])

    blocks = []
    for study, subset in data.groupby('Dataset'):
        coverage = subset.groupby('Indicator').Contrast.agg(lambda names: tuple(sorted(names)))
        profiles = [
            [subset.pivot(index='Indicator', columns='Contrast', values=field) for field in pair]
            for pair in label_pairs
        ]
        for contrasts, indicators in coverage.groupby(coverage):
            mfa, model = [
                np.stack([profile[side].loc[indicators.index, list(contrasts)].to_numpy(dtype=int)
                          for profile in profiles], axis=-1)
                for side in (0, 1)
            ]
            columns = [keys.get_loc((study, contrast)) for contrast in contrasts]
            blocks.append((columns, mfa, model))
    return blocks, inactive


def sample_by_contrast(blocks, inactive, n_contrasts, n_metrics, permutations, seed):
    """Generate aligned match counts by contrast from each accepted permutation."""
    rng = np.random.default_rng(seed)
    samples = np.empty((permutations, n_contrasts, n_metrics), dtype=int)
    accepted = 0
    while accepted < permutations:
        counts = np.zeros((BATCH_SIZE, n_contrasts, n_metrics), dtype=int)
        valid = np.ones(BATCH_SIZE, dtype=bool)
        for columns, mfa, model in blocks:
            order = rng.random((BATCH_SIZE, len(mfa))).argsort(axis=1)
            permuted = model[order]
            if inactive is not None:
                # The assessed panel excludes pairs that are inactive on both sides.
                valid &= ~((mfa[:, :, 0] == inactive) & (permuted[:, :, :, 0] == inactive)).any(axis=(1, 2))
            counts[:, columns, :] += (mfa == permuted).sum(axis=1)
        draws = counts[valid][:permutations - accepted]
        samples[accepted:accepted + len(draws)] = draws
        accepted += len(draws)
    return samples


def summarise_permutations(data, label_pairs, metrics, permutations, seed):
    groups = data.groupby(['Dataset', 'Contrast'])
    sizes = groups.size()
    keys = sizes.index
    if not len(keys):
        return [], {}
    blocks, inactive = build_blocks(data, label_pairs, keys)
    samples = sample_by_contrast(blocks, inactive, len(keys), len(metrics), permutations, seed)
    observed = np.column_stack([
        data[left].eq(data[right]).groupby([data.Dataset, data.Contrast]).sum().reindex(keys)
        for left, right in label_pairs
    ])
    studies = keys.get_level_values('Dataset')
    scopes = [('pooled', 'All', 'All', np.arange(len(keys)))]
    scopes += [('study', study, 'All', np.flatnonzero(studies == study)) for study in studies.unique()]
    scopes += [('contrast', study, contrast, [i]) for i, (study, contrast) in enumerate(keys)]

    rows = []
    histograms = {}
    for scope, study, contrast, columns in scopes:
        n_pairs = sizes.iloc[columns].sum()
        seen = observed[columns].sum(axis=0)
        null = samples[:, columns, :].sum(axis=1)
        mean = null.mean(axis=0)
        exceedances = (null >= seen).sum(axis=0)
        for i, metric in enumerate(metrics):
            rows.append(dict(
                Scope=scope, Dataset=study, Contrast=contrast, Metric=metric,
                N_pairs=n_pairs, Observed_matches=seen[i], Observed_fraction=seen[i] / n_pairs,
                Null_mean_fraction=mean[i] / n_pairs, N_at_least_observed=exceedances[i],
                P_one_sided=(exceedances[i] + 1) / (permutations + 1),
            ))
            if metric == 'Class_agreement' and scope in ('pooled', 'contrast'):
                histograms[(scope, study, contrast)] = np.bincount(null[:, i])
    return rows, histograms


def compute_agreement(data, permutations, seed):
    """Evaluate coarse agreement, exact label agreement and agreement of C_adj signs."""
    if permutations <= 0:
        raise ValueError('The number of permutations must be positive')
    rows, histograms = summarise_permutations(
        data, [CLASS_COLUMNS, JOINT_COLUMNS], METRICS[:2], permutations, seed
    )
    continuous = data.dropna(subset=SIGN_COLUMNS)
    numerical_rows, _ = summarise_permutations(
        continuous, [SIGN_COLUMNS], METRICS[2:], permutations, seed
    )
    rows += numerical_rows
    result = pd.DataFrame(rows)
    for _, family in result.groupby('Scope'):
        ordered = family.P_one_sided.sort_values()
        adjusted = (ordered * np.arange(len(ordered), 0, -1)).cummax().clip(upper=1)
        result.loc[ordered.index, 'P_Holm_within_scope'] = adjusted
    result['Scope'] = pd.Categorical(result.Scope, ['pooled', 'study', 'contrast'], ordered=True)
    result['Metric'] = pd.Categorical(result.Metric, METRICS, ordered=True)
    result = result.sort_values(['Scope', 'Dataset', 'Contrast', 'Metric']).reset_index(drop=True)
    return result, histograms


def readable_table(table):
    observed = 100 * table.Observed_fraction
    null = 100 * table.Null_mean_fraction
    return pd.DataFrame({
        'Dataset': table.Dataset.replace('All', 'Gerosa + Ishii'),
        'Contrast': table.Contrast.replace('All', 'All contrasts').str.replace(' -> ', ' → '),
        'Metric': table.Metric.cat.rename_categories(METRIC_TITLES),
        'Pairs': table.N_pairs,
        'Matches': table.Observed_matches,
        'Observed_pct': observed.round(2),
        'Null_mean_pct': null.round(2),
        'Excess_pp': (observed - null).round(2),
        'P_one_sided': table.P_one_sided,
        'P_Holm': table.P_Holm_within_scope,
    })


def draw_histogram(axis, counts, observed, x_limits):
    positions = np.flatnonzero(counts)
    # Highlight the inclusive right tail, even when no draw reached it.
    axis.axvspan(observed - .5, x_limits[1], color=TAIL_COLOR, alpha=.1, linewidth=0)
    colors = np.where(positions >= observed, TAIL_COLOR, NULL_COLOR)
    axis.bar(positions, counts[positions] / counts.sum(), width=.86, color=colors)
    axis.axvline(observed, color=OBSERVED_COLOR, linewidth=1.6)
    axis.set_xlim(x_limits)
    axis.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=6))
    axis.yaxis.set_major_formatter(PercentFormatter(xmax=1))
    axis.set_axisbelow(True)
    axis.grid(axis='y', alpha=.2)
    axis.spines[['top', 'right']].set_visible(False)


def save_figures(figure, stem, dpi):
    stem.parent.mkdir(parents=True, exist_ok=True)
    for extension, metadata in (
        ('png', {}),
        ('svg', {'Date': None}),
        ('pdf', {'CreationDate': None, 'ModDate': None}),
    ):
        figure.savefig(stem.with_suffix(f'.{extension}'), dpi=dpi, metadata=metadata)
    plt.close(figure)


def plot_null_distributions(table, histograms, output_dir):
    primary = table.loc[table.Metric.eq('Class_agreement')].set_index(['Scope', 'Dataset', 'Contrast'])
    pooled_key = ('pooled', 'All', 'All')
    pooled = primary.loc[pooled_key]
    counts = histograms[pooled_key]
    observed = int(pooled.Observed_matches)
    support = np.flatnonzero(counts)
    limits = (min(support[0], observed) - 2, max(support[-1], observed) + 3)
    figure, axis = plt.subplots(figsize=(8, 4.5), layout='constrained')
    draw_histogram(axis, counts, observed, limits)
    axis.set(xlabel='Number of matching DRF classes', ylabel='Share of permutations')
    axis.set_title(f'H1 permutation test — Gerosa and Ishii\n'
                   f'{observed}/{pooled.N_pairs} matches  ·  '
                   f'{pooled.N_at_least_observed:,}/{counts.sum():,} draws in tail  ·  '
                   f'One-sided p = {pooled.P_one_sided:.3g}', pad=10)
    legend = [
        Patch(color=NULL_COLOR, label='Null distribution'),
        Patch(color=TAIL_COLOR, label='Right tail'),
        Line2D([0], [0], color=OBSERVED_COLOR, label='Observed'),
    ]
    axis.legend(handles=legend, loc='upper left', frameon=False)
    save_figures(figure, output_dir / 'figures/permutation_null_pooled', dpi=350)

    contrasts = primary.xs('contrast', level='Scope')
    n_columns = min(4, len(contrasts))
    n_rows = (len(contrasts) + n_columns - 1) // n_columns
    figure = plt.figure(figsize=(3.6 * n_columns, 2.7 * n_rows + .6), layout='constrained')
    layout = figure.add_gridspec(n_rows + 1, n_columns, height_ratios=[1] * n_rows + [.23])
    figure.suptitle('H1 permutation test by contrast — DRF class agreement', fontweight='bold')
    figure.supylabel('Share of permutations')
    maximum = max(contrasts.Observed_matches.max(),
                  max(len(counts) - 1 for key, counts in histograms.items() if key[0] == 'contrast'))
    limits = (-.5, maximum + 1.5)
    reference_axis = None
    for i, ((dataset, contrast), row) in enumerate(contrasts.iterrows()):
        axis = figure.add_subplot(layout[i // n_columns, i % n_columns],
                                  sharex=reference_axis, sharey=reference_axis)
        if reference_axis is None:
            reference_axis = axis
        draw_histogram(axis, histograms[('contrast', dataset, contrast)], row.Observed_matches, limits)
        axis.tick_params(labelbottom=i + n_columns >= len(contrasts), labelleft=i % n_columns == 0)
        name = contrast.replace(' -> ', ' → ')
        axis.set_title(f'{dataset} · {name}\n{row.Observed_matches}/{row.N_pairs}'
                       f'  ·  p = {row.P_one_sided:.3g}  ·  Holm = {row.P_Holm_within_scope:.3g}',
                       fontsize=10)
    footer = figure.add_subplot(layout[-1, :])
    footer.set_axis_off()
    footer.text(.5, .82, 'Number of matching DRF classes', ha='center', va='center')
    footer.legend(handles=legend, loc='lower center', ncols=3, frameon=False)
    save_figures(figure, output_dir / 'supplement/permutation_null_by_contrast', dpi=250)


def direction_disagreements(data):
    """Trace cases that share a coarse class but have different direction labels."""
    rows = data.loc[data.Class_agreement.eq(True) & data.Joint_agreement.eq(False)].copy()
    rows['Both_backgrounds_zero'] = rows.MFA_C_mu.eq(0) & rows.Model_C_tilde.eq(0)
    return rows[[
        'Dataset', 'Contrast', 'Indicator', 'Mapping', 'MFA_DRF_class', 'Model_DRF_class',
        'MFA_direction', 'Model_direction', 'MFA_C_adj', 'Model_C_adj',
        'MFA_C_mu', 'Model_C_tilde', 'Both_backgrounds_zero',
    ]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=OUT / 'reaction_level.csv')
    parser.add_argument('--output', type=Path, default=OUT / 'permutation_test.csv')
    parser.add_argument('--direction-audit', type=Path)
    parser.add_argument('--permutations', type=int, default=DEFAULT_PERMUTATIONS)
    parser.add_argument('--seed', type=int, default=DEFAULT_SEED)
    args = parser.parse_args()
    data = prepare(pd.read_csv(args.input))
    table, histograms = compute_agreement(data, args.permutations, args.seed)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    readable_table(table).to_csv(args.output, index=False, float_format='%.8g')
    plot_null_distributions(table, histograms, args.output.parent)
    audit = args.direction_audit or args.output.with_name('direction_disagreements.csv')
    audit.parent.mkdir(parents=True, exist_ok=True)
    direction_disagreements(data).to_csv(audit, index=False, na_rep='NA')


if __name__ == '__main__':
    main()
