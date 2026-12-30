"""Compare DRF classifications from paired tINIT+pFBA and 13C-MFA fluxes."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path

os.environ.setdefault('MPLCONFIGDIR', '/tmp/dpfa-h1-matplotlib')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator

from dpfa.utils import flux_utils


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / 'inputs/h1'
BACKGROUND_SOURCE = ROOT / 'results_benchmarking/b1/changes/verification_sources/background_verification.csv'
OUT = ROOT / 'results_benchmarking/h1'
BACKGROUND_MATCH_ATOL = 1e-12
DRF_TYPES = ('On', 'Off', 'Reversed', 'Counter', 'Major', 'Minor',
             'Expected', 'Unchanged', 'Inactive')
PAIRED_COLUMNS = [
    'Dataset', 'Contrast', 'Control', 'Condition', 'Indicator', 'Mapping',
    'Mapping_type', 'Model_reaction_ID', 'MFA_control', 'MFA_condition',
    'Model_control', 'Model_condition', 'DRF_class_production',
]
REACTION_EXPORT_COLUMNS = [
    'Dataset', 'Contrast', 'Indicator', 'Mapping', 'Status',
    'MFA_DRF_class', 'Model_DRF_class', 'MFA_direction', 'Model_direction',
    'Class_agreement', 'Direction_agreement', 'Informativeness_agreement', 'Joint_agreement',
    'MFA_C_adj', 'MFA_C_mu', 'Model_C_adj', 'Model_C_tilde',
]


def load_panel(pairs_path, states_path):
    pairs = pd.read_csv(pairs_path, usecols=PAIRED_COLUMNS, float_precision='round_trip')
    states = pd.read_csv(
        states_path, usecols=['Dataset', 'State', 'Indicator', 'Mapping', 'chain_status']
    )
    if pairs.duplicated(['Dataset', 'Contrast', 'Indicator']).any():
        raise ValueError('Duplicate MFA indicators within a contrast')

    for state in ('Control', 'Condition'):
        field = f'Chain_status_{state.lower()}'
        lookup = states.rename(columns={'State': state, 'chain_status': field})
        pairs = pairs.merge(
            lookup, on=['Dataset', state, 'Indicator', 'Mapping'],
            how='left', validate='many_to_one',
        )
        if pairs[field].isna().any():
            raise ValueError(f'Missing mapping audit for {state.lower()} states')

    unique_mapping = pairs.Mapping_type.isin(['single_reaction', 'chain_anchor'])
    divergent = pairs[['Chain_status_control', 'Chain_status_condition']].eq(
        'chain_members_diverge_in_model'
    ).any(axis=1)
    mfa_measured = np.isfinite(pairs[['MFA_control', 'MFA_condition']]).all(axis=1)
    model_available = np.isfinite(pairs[['Model_control', 'Model_condition']]).all(axis=1)
    pairs['Status'] = np.select(
        [~mfa_measured, ~unique_mapping, divergent, ~model_available],
        ['missing_MFA_pair', 'composite_indicator', 'divergent_chain', 'missing_model_pair'],
        default='paired',
    )
    eligible = pairs.loc[pairs.Status.eq('paired')]
    if eligible.Model_reaction_ID.isna().any() or eligible.duplicated(
        ['Dataset', 'Contrast', 'Model_reaction_ID']
    ).any():
        raise ValueError('Expected one mapped model reaction per eligible contrast–indicator pair')
    return pairs


def load_backgrounds(path):
    audit = pd.read_csv(path, float_precision='round_trip').set_index(
        ['Dataset', 'Contrast'], verify_integrity=True
    )
    growth = audit[['Growth_control', 'Growth_condition']]
    if not (np.isfinite(growth) & growth.gt(0)).to_numpy().all():
        raise ValueError('Expected finite positive growth rates in both contrast states')
    growth_background = (growth.Growth_condition - growth.Growth_control) / growth.sum(axis=1)
    if not np.allclose(growth_background, audit.C_mu, rtol=0, atol=BACKGROUND_MATCH_ATOL):
        raise ValueError('Recomputed growth backgrounds differ from the audited values')

    fields = ['C_tilde', 'C_tilde_minus', 'C_tilde_plus']
    model_backgrounds = []
    # H1 uses the same fixed Adaptive tINIT panel as the paired MFA measurements.
    audit['Model_background_source'] = [
        f"inputs/main/tinit/{ds.lower()}/{condition}_vs_{control}/drf.csv"
        for ds, contrast in audit.index
        for control, condition in [contrast.split(" -> ")]
    ]
    for source in audit.Model_background_source:
        bounds = pd.read_csv(ROOT / source, usecols=fields, float_precision='round_trip')
        bounds = bounds.drop_duplicates()
        if len(bounds) != 1 or not np.isfinite(bounds.to_numpy()).all():
            raise ValueError(f'Expected one finite production background in {source}')
        model_backgrounds.append(bounds.iloc[0].to_dict())
    model = pd.DataFrame(model_backgrounds, index=audit.index).add_prefix('Model_')
    if not np.allclose(model.Model_C_tilde, audit.Production_background, rtol=0,
                       atol=BACKGROUND_MATCH_ATOL):
        raise ValueError('Production DRF backgrounds differ from the audited values')
    result = audit.drop(columns=['C_mu', 'Production_background']).join(model)
    result['MFA_C_mu'] = growth_background
    result['Model_minus_growth'] = result.Model_C_tilde - result.MFA_C_mu
    result['Numerical_match'] = result.Model_minus_growth.abs().le(BACKGROUND_MATCH_ATOL)
    return result


def classify_pair_fluxes(panel, source, background):
    fluxes = panel[[f'{source}_control', f'{source}_condition']].set_axis(
        ['flux_control', 'flux_experimental'], axis=1
    )
    drf, _ = flux_utils.classify_canberra_magnitude(fluxes, background=background)
    direction = drf.DRF_category.str.extract(r' (Increased|Decreased)$', expand=False)
    reversed_flux = drf.DRF_class.eq('Reversed')
    direction.loc[reversed_flux] = drf.loc[reversed_flux, 'reversal_direction']
    for kind, state in [('On', 'flux_experimental'), ('Off', 'flux_control')]:
        structural = drf.DRF_class.eq(kind)
        direction.loc[structural] = np.where(
            fluxes.loc[structural, state].gt(0), f'{kind}_positive', f'{kind}_negative'
        )
    return pd.DataFrame({
        f'{source}_DRF_class': drf.DRF_class,
        f'{source}_direction': direction,
        f'{source}_informative': drf.DRF_class.isin(flux_utils.DRF_INFORMATIVE_CLASSES),
        f'{source}_C_adj': drf.C_adj,
    })


def compare(pairs, backgrounds):
    eligible = pairs.loc[pairs.Status.eq('paired')]
    classified = []
    for key, panel in eligible.groupby(['Dataset', 'Contrast'], sort=False):
        background = backgrounds.loc[key]
        model = classify_pair_fluxes(panel, 'Model', (
            background.Model_C_tilde, background.Model_C_tilde_minus, background.Model_C_tilde_plus
        ))
        expected = panel.DRF_class_production
        if background.Model_C_tilde == 0:
            # Saved flux audits predate the zero-background classification rule.
            expected = expected.mask(
                expected.eq('Counter'), model.Model_direction.map({'Increased': 'Major', 'Decreased': 'Minor'})
            )
        if not model.Model_DRF_class.eq(expected).all():
            raise ValueError(f'Model DRF classes differ from saved production classifications in {key}')
        classified.append(pd.concat([
            classify_pair_fluxes(panel, 'MFA', (background.MFA_C_mu,) * 3), model,
        ], axis=1))
    if not classified:
        raise ValueError('No comparable reaction–contrast pairs')
    calls = pd.concat(classified).convert_dtypes()
    calls['Class_agreement'] = calls.MFA_DRF_class.eq(calls.Model_DRF_class)
    both_directional = calls.MFA_direction.notna() & calls.Model_direction.notna()
    direction_match = calls.MFA_direction.eq(calls.Model_direction)
    calls['Direction_agreement'] = direction_match.where(both_directional)
    calls['Informativeness_agreement'] = calls.MFA_informative.eq(calls.Model_informative)
    calls['Joint_agreement'] = (
        calls.Class_agreement & calls.Informativeness_agreement
        & (direction_match.fillna(False)
           | (calls.MFA_direction.isna() & calls.Model_direction.isna()))
    )
    results = pairs.join(calls).join(
        backgrounds[['MFA_C_mu', 'Model_C_tilde']],
        on=['Dataset', 'Contrast'], validate='many_to_one',
    )
    both_inactive = results.MFA_DRF_class.eq('Inactive') & results.Model_DRF_class.eq('Inactive')
    results.loc[both_inactive.fillna(False), 'Status'] = 'both_inactive'
    outcomes = ['Class_agreement', 'Direction_agreement', 'Informativeness_agreement',
                'Joint_agreement']
    results.loc[results.Status.ne('paired'), outcomes] = pd.NA
    return results


def summarise(results):
    assessed = results.loc[results.Status.eq('paired')]
    counts = (
        assessed.groupby(['MFA_DRF_class', 'Joint_agreement']).size().unstack(fill_value=0)
        .reindex(index=DRF_TYPES, columns=[True, False], fill_value=0)
        .rename_axis('MFA_DRF_type').rename(columns={True: 'Concordant', False: 'Discordant'})
    )

    rows = []
    groups = [('All', 'All', results)]
    groups += [(dataset, 'All', group) for dataset, group in results.groupby('Dataset')]
    groups += [(dataset, contrast, group)
               for (dataset, contrast), group in results.groupby(['Dataset', 'Contrast'])]
    for dataset, contrast, group in groups:
        row = dict(Dataset=dataset, Contrast=contrast, N_source=len(group),
                   N_assessed=int(group.Status.eq('paired').sum()))
        for metric in ('Class', 'Direction', 'Informativeness', 'Joint'):
            outcome = group[f'{metric}_agreement']
            row[f'N_{metric.lower()}_comparable'] = int(outcome.notna().sum())
            row[f'N_{metric.lower()}_concordant'] = int(outcome.sum())
        rows.append(row)
    if counts.to_numpy().sum() != len(assessed) or counts.Concordant.sum() != assessed.Joint_agreement.sum():
        raise ValueError('Counts by DRF type do not reconcile with reaction-level outcomes')
    return counts, pd.DataFrame(rows)


def class_confusion_matrix(results):
    assessed = results.loc[results.Status.eq('paired')]
    matrix = (
        pd.crosstab(assessed.MFA_DRF_class, assessed.Model_DRF_class)
        .reindex(index=DRF_TYPES, columns=DRF_TYPES, fill_value=0)
        .rename_axis(index='MFA_DRF_type', columns='Model_DRF_type')
    )
    values = matrix.to_numpy()
    if values.sum() != len(assessed) or values.trace() != assessed.Class_agreement.sum():
        raise ValueError('Class confusion matrix does not reconcile with reaction-level outcomes')
    return matrix


def draw_matrix(axis, matrix, upper, *, annotation_size=10, show_zeros=True):
    colors = LinearSegmentedColormap.from_list(
        'h3a_blue', ['#f5f8fa', '#397ca5', '#24506d']
    )
    values = matrix.to_numpy()
    heatmap = axis.imshow(values, cmap=colors, vmin=0, vmax=upper, interpolation='nearest')
    axis.set_xticks(np.arange(len(matrix.columns)), matrix.columns, rotation=35, ha='right')
    axis.set_yticks(np.arange(len(matrix.index)), matrix.index)
    axis.tick_params(which='both', length=0)
    axis.spines[:].set_visible(False)
    edges = np.arange(len(matrix.index) + 1) - 0.5
    axis.set_xticks(edges, minor=True)
    axis.set_yticks(edges, minor=True)
    axis.grid(which='minor', color='white', linewidth=1)

    for position in range(len(matrix.index)):
        axis.add_patch(Rectangle((position - 0.47, position - 0.47), 0.94, 0.94,
                                 fill=False, edgecolor='#52947d', linewidth=1.5))
    for (row, column), value in np.ndenumerate(values):
        if not show_zeros and value == 0:
            continue
        color = 'white' if value >= upper * 0.45 else '#182936' if value else '#667681'
        axis.text(column, row, str(value), ha='center', va='center', color=color,
                  fontsize=annotation_size)
    return heatmap


def add_colorbar(figure, heatmap, axes):
    scale = figure.colorbar(heatmap, ax=axes, shrink=.84, pad=.035)
    scale.set_label('Number of reaction–contrast pairs')
    scale.locator = MaxNLocator(integer=True)
    scale.update_ticks()


def save_figure(figure, stem, dpi):
    stem.parent.mkdir(parents=True, exist_ok=True)
    for suffix in ('png', 'svg', 'pdf'):
        metadata = {'Date': None} if suffix == 'svg' else (
            {'CreationDate': None, 'ModDate': None} if suffix == 'pdf' else {}
        )
        figure.savefig(stem.with_suffix(f'.{suffix}'), dpi=dpi, metadata=metadata)
    plt.close(figure)


def plot(matrix, folder):
    figure, axis = plt.subplots(figsize=(8, 7), layout='constrained')
    heatmap = draw_matrix(axis, matrix, max(1, matrix.to_numpy().max()))
    axis.set_xlabel('DRF type from tINIT+pFBA')
    axis.set_ylabel('DRF type from ¹³C-MFA')
    axis.set_title('Hypothesis Test 1 — DRF class agreement', fontweight='bold', pad=12)
    add_colorbar(figure, heatmap, axis)
    save_figure(figure, folder / 'main', dpi=350)


def plot_by_contrast(matrices, stem):
    columns = min(4, len(matrices))
    rows = (len(matrices) + columns - 1) // columns
    figure, grid = plt.subplots(rows, columns, squeeze=False, layout='constrained',
                               figsize=(4.1 * columns + 1, 3.8 * rows + .7))
    figure.suptitle('Hypothesis Test 1 — DRF class agreement by contrast', fontweight='bold')
    figure.supxlabel('DRF type from tINIT+pFBA')
    figure.supylabel('DRF type from ¹³C-MFA')
    upper = max(1, max(matrix.to_numpy().max() for matrix in matrices.values()))
    axes = list(grid.flat)
    for index, (axis, ((dataset, contrast), matrix)) in enumerate(zip(axes, matrices.items())):
        heatmap = draw_matrix(axis, matrix, upper, annotation_size=8, show_zeros=False)
        axis.tick_params(labelleft=index % columns == 0,
                         labelbottom=index + columns >= len(matrices), labelsize=8)
        count = matrix.to_numpy().sum()
        matched = matrix.to_numpy().trace()
        agreement = f'{matched}/{count} class matches ({matched / count:.0%})' if count else 'No assessed pairs'
        axis.set_title(f'{dataset} · {contrast.replace(" -> ", " → ")}\n{agreement}', fontsize=10)
    for axis in axes[len(matrices):]:
        axis.set_visible(False)
    add_colorbar(figure, heatmap, axes[:len(matrices)])
    save_figure(figure, stem, dpi=250)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pairs', type=Path, default=SOURCE / 'mfa_changes.csv')
    parser.add_argument('--states', type=Path, default=SOURCE / 'mfa_states.csv')
    parser.add_argument('--backgrounds', type=Path, default=BACKGROUND_SOURCE)
    parser.add_argument('--output', type=Path, default=OUT)
    args = parser.parse_args()

    pairs = load_panel(args.pairs, args.states)
    backgrounds = load_backgrounds(args.backgrounds)
    contrast_index = pd.MultiIndex.from_frame(pairs[['Dataset', 'Contrast']].drop_duplicates())
    backgrounds = backgrounds.loc[contrast_index]
    results = compare(pairs, backgrounds)
    counts, summary = summarise(results)
    matrix = class_confusion_matrix(results)
    matrices = {
        key: class_confusion_matrix(panel)
        for key, panel in results.groupby(['Dataset', 'Contrast'], sort=False)
    }
    pd.testing.assert_frame_equal(sum(matrices.values()), matrix)
    args.output.mkdir(parents=True, exist_ok=True)
    results.to_csv(args.output / 'reaction_level.csv', columns=REACTION_EXPORT_COLUMNS,
                   index=False, na_rep='NA')
    counts.to_csv(args.output / 'counts_by_drf_type.csv')
    summary.to_csv(args.output / 'agreement_summary.csv', index=False)
    backgrounds.to_csv(args.output / 'background_audit.csv', float_format='%.17g')
    matrix.to_csv(args.output / 'drf_class_confusion_matrix.csv')
    plot(matrix, args.output / 'figures')
    supplement = args.output / 'supplement' / 'drf_class_confusion_by_contrast'
    plot_by_contrast(matrices, supplement)
    (pd.concat(matrices, names=['Dataset', 'Contrast'])
     .stack().rename('N').reset_index().to_csv(supplement.with_suffix('.csv'), index=False))
    manifest = dict(status='PASS', epsilon=flux_utils.EPSILON_DEFAULT,
                    contrasts=int(results[['Dataset', 'Contrast']].drop_duplicates().shape[0]),
                    background_match_atol=BACKGROUND_MATCH_ATOL,
                    backgrounds_matching=int(backgrounds.Numerical_match.sum()),
                    status_counts=results.Status.value_counts().to_dict(),
                    class_concordant=int(matrix.to_numpy().trace()),
                    joint_concordant=int(counts.Concordant.sum()),
                    sources_sha256={str(path): sha256(path.read_bytes()).hexdigest()
                                    for path in [args.pairs, args.states, args.backgrounds,
                                                 *(ROOT / source for source in backgrounds.Model_background_source)]})
    (args.output / 'verification.json').write_text(json.dumps(manifest, indent=2) + '\n')


if __name__ == '__main__':
    main()
