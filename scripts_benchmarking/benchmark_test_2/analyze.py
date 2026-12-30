"""Benchmark Test 2 from frozen methods, DPFA v1 + ORA and audited references."""
from pathlib import Path
from itertools import permutations
import hashlib
import json
import sys

import numpy as np
import pandas as pd

from ablation import production_files
from aggregation import aggregate
from core import FREQUENCY_THRESHOLD, frequent_pathways, frequency_comparison, method_metrics, ora, rank_scores, tie_aware_ap
from reference import KEY, ROOT, SOURCES, load_reference

sys.path.insert(0, str(ROOT))
from scripts_benchmarking.drf_v1 import HIT_CATEGORIES, SOURCE as DRF_V1_SOURCE, THRESHOLDS, classify

SCORES = ROOT / 'inputs/b2/comparators.csv'
ANNOTATION = ROOT / 'inputs/b2/memberships.csv'
OUT = ROOT / 'results_benchmarking/b2'
COMPARATORS = ROOT / 'results/main_init'
DELTA_TABLES = [COMPARATORS / ds / 'deltafba/b2_pathways.csv' for ds in ('gerosa', 'ishii')]
DRF_V1, *DRF_V1_SENSITIVITY = [f'DPFA v1 + ORA ({threshold:.0%})' for threshold in THRESHOLDS]
METHODS = ['DPFA', DRF_V1, 'DeltaFBA + author enrichment', 'GS-DFA + author enrichment',
           'paired dFVA + ORA', 'scCellFie', 'Pathway size']
LABELS = ['r-DPFA', DRF_V1, 'ΔFBA', 'GS-DFA', 'Paired dFVA + ORA', 'scCellFie', 'Pathway size']
SENSITIVITY = 'scCellFie (abs mean difference)'
ALL_METHODS = METHODS + [SENSITIVITY]
RANK_COLUMNS = ['rank', 'best_rank', 'worst_rank', 'percentile_rank', 'top5', 'top10']
GROUP = ['dataset', 'contrast', 'method']
NATIVE = {'scCellFie': ('sccellfie', 'pathway_changes.csv', 'feature'),
          'paired dFVA + ORA': ('dfva', 'pathway_changes_ORA.csv', 'pathway_id')}
CRITERIA = {
    'DPFA': ('native', 'Y_dev >= 1'),
    DRF_V1: ('native', 'BH q < 0.05 across all 75 pathways and hits > 0'),
    'DeltaFBA + author enrichment': ('native', 'Saved directional Fisher calls (BH q < 0.1 and odds > 1)'),
    'GS-DFA + author enrichment': ('native', 'Saved author PMF calls (BH q < 0.05 and hits > 0)'),
    'paired dFVA + ORA': ('native', 'Saved hypergeometric ORA (BH q < 0.05 and disjoint hits > 0)'),
    'scCellFie': ('native', 'Saved post hoc calls, where available'),
    'Pathway size': ('external', 'Top-10'),
    SENSITIVITY: ('unavailable', 'Ranking sensitivity only'),
}


def read(path):
    return pd.read_csv(path, float_precision='round_trip')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(frame, path):
    frame.to_csv(path, index=False, float_format='%.17g', na_rep='NA')


def native_file(dataset, method):
    folder, filename, _ = NATIVE[method]
    return COMPARATORS / dataset.lower() / folder / filename.lower()


def load_scores():
    annotation = read(ANNOTATION)
    panel = annotation[['pathway_id', 'KEGG_ID', 'pathway']].drop_duplicates()
    size = annotation.groupby('pathway_id').reaction_id.nunique()
    comparators = read(SCORES)
    frames = [comparators, *map(read, DELTA_TABLES)]
    for dataset, contrast in comparators[['dataset', 'contrast']].drop_duplicates().itertuples(index=False):
        _, path = production_files(dataset, contrast)
        scores = read(path).set_index('Pathways', verify_integrity=True)
        base = panel.assign(dataset=dataset, contrast=contrast, structurally_available=True)
        paths = base.pathway
        y = paths.map(scores.Y_dev)
        dpfa = base.assign(method='DPFA', score=y, tested=y.notna(), threshold=1,
                           status=np.where(y.notna(), 'tested', 'not_tested'),
                           pathway_call=paths.map(scores.significant), n_native_family=len(scores),
                           n_members=paths.map(scores.n_reactions), n_active=paths.map(scores.n_active),
                           n_native_pathway_calls=scores.significant.sum(), score_zero=y.eq(0),
                           call_kind='native_score_threshold', score_kind='production_Y_dev',
                           call_criterion='Y_dev >= saved T_Y')
        baseline = base.assign(method='Pathway size', score=base.pathway_id.map(size),
                               tested=True, status='tested', score_zero=False,
                               call_kind='not_used_for_ranking', score_kind='unique annotated reactions',
                               warning='unique annotated reactions')
        frames.extend([rank_scores(dpfa), rank_scores(baseline)])
    frozen = pd.concat(frames, ignore_index=True)
    for col in ['pathway_call', 'top5', 'top10']:
        frozen[col] = frozen[col].astype('boolean')
    annotation = read(ANNOTATION)
    assert not annotation.duplicated(['pathway', 'reaction_id']).any()
    assert set(frozen.KEGG_ID) == set(annotation.KEGG_ID)
    assert not frozen.duplicated(GROUP + ['KEGG_ID']).any()
    assert frozen.groupby(GROUP).size().eq(75).all()
    frozen_methods = set(ALL_METHODS) - {DRF_V1}
    assert set(frozen.method) == frozen_methods
    assert frozen.groupby(['dataset', 'contrast']).size().eq(75*len(frozen_methods)).all()
    assert len(frozen[['dataset', 'contrast']].drop_duplicates()) == 12
    panel = set(annotation.KEGG_ID)
    assert frozen.groupby(GROUP).KEGG_ID.agg(set).map(lambda keys: keys == panel).all()
    for _, group in frozen.groupby(GROUP):
        ranked = rank_scores(group).set_index('pathway_id').sort_index()
        pd.testing.assert_frame_equal(
            ranked[RANK_COLUMNS], group.set_index('pathway_id').sort_index()[RANK_COLUMNS],
            check_dtype=False, check_exact=True)
    return frozen


def drf_v1_scores(scores):
    memberships = read(ANNOTATION).groupby('pathway_id').reaction_id.agg(set).to_dict()
    fixed_panel = scores.loc[scores.method.eq('DPFA'), KEY + ['pathway_id', 'pathway']]
    results = []
    for (dataset, contrast), panel in fixed_panel.groupby(['dataset', 'contrast']):
        drf_path, _ = production_files(dataset, contrast)
        fluxes = read(drf_path).set_index('reaction_id', verify_integrity=True)
        control, experiment = fluxes.flux_control, fluxes.flux_experimental
        assert np.isfinite(control).all() and np.isfinite(experiment).all()
        active = set(fluxes.index[control.abs().ge(1e-6) | experiment.abs().ge(1e-6)])
        for threshold, method in zip(THRESHOLDS, [DRF_V1, *DRF_V1_SENSITIVITY]):
            categories = classify(control, experiment, threshold)
            hits = set(categories.index[categories.isin(HIT_CATEGORIES)])
            assert hits <= active
            enrichment = ora(memberships, active, hits, empty_pathway_p=1.0)
            assert len(enrichment) == 75 and enrichment.loc[enrichment.n_hits.eq(0), 'p_value'].eq(1).all()
            result = panel.merge(enrichment, on='pathway_id', validate='one_to_one').assign(
                method=method, score=lambda d: -d.p_value, score_zero=lambda d: d.score.eq(0),
                pathway_call=lambda d: (d.adjusted_p_value.lt(.05) & d.n_hits.gt(0)).astype('boolean'),
                reaction_threshold=threshold, n_native_family=len(enrichment), n_active=lambda d: d.n_members,
                n_native_pathway_calls=lambda d: int(d.pathway_call.sum()),
                tested=True, structurally_available=True, status='tested',
                score_kind='Negative raw hypergeometric p-value', call_kind='native',
                call_criterion=CRITERIA[DRF_V1][1],
            )
            ranks = rank_scores(result)
            assert len(ranks) == 75 and ranks['rank'].notna().all()
            results.append(ranks)
    return pd.concat(results, ignore_index=True)


def select(scores):
    """Fix method selections once, independently of any literature labels."""
    native = {}
    for dataset in ('Gerosa', 'Ishii'):
        for method, (_, _, pathway_column) in NATIVE.items():
            saved = read(native_file(dataset, method)).set_index(['contrast', pathway_column], verify_integrity=True)
            group = scores[scores.dataset.eq(dataset) & scores.method.eq(method)]
            assert set(saved.index) == set(zip(group.contrast, group.pathway_id))
            native[dataset, method] = saved.called.astype('boolean')
    dpfa = scores[scores.method.eq('DPFA')]
    threshold = dpfa.score.ge(1)
    assert threshold.equals(dpfa.pathway_call.fillna(False).astype(bool))
    selections = {}
    for (dataset, contrast, method), group in scores.groupby(GROUP):
        ranking = group.dropna(subset=['rank'])
        probability = pd.Series(np.nan, index=group.index)
        limit = None
        if method == 'Pathway size':
            limit = 10
            width = ranking.worst_rank - ranking.best_rank + 1
            probability.loc[ranking.index] = ((limit - ranking.best_rank + 1) / width).clip(0, 1)
            assert np.isclose(probability.sum(), limit)
            count = limit
            selected = ranking
        else:
            flags = group.pathway_call
            if (dataset, method) in native:
                flags = group.pathway_id.map(native[dataset, method].loc[contrast]).astype('boolean')
            count = np.nan
            selected = ranking.iloc[:0]
            if flags.notna().any():
                probability = flags.astype('Float64').astype(float)
                selected = ranking.loc[ranking.index.intersection(flags.index[flags.fillna(False)])]
                count = int(flags.sum())
                assert len(selected) == count
        selections[dataset, contrast, method] = (ranking, selected, probability, count, limit)
    return selections


def evaluate(scores, selections, reference, methods=ALL_METHODS):
    targets = reference.groupby(['dataset', 'contrast']).KEGG_ID.agg(set).to_dict()
    contrasts = scores.groupby('dataset').contrast.unique()
    cross = []
    metrics = []
    for (dataset, contrast, method), (ranking, selected, probability, count, limit) in selections.items():
        group = scores.loc[probability.index]
        for donor in contrasts[dataset]:
            expected = targets.get((dataset, donor), set())
            is_target = group.KEGG_ID.isin(expected)
            row = dict(dataset=dataset, contrast=contrast, method=method, reference_contrast=donor,
                       r=len(expected), n_selected=count,
                       AP_full=tie_aware_ap(ranking, expected),
                       AP_at_10=tie_aware_ap(ranking[ranking.worst_rank.le(10)], expected),
                       AP_selected=tie_aware_ap(selected, expected, limit) if pd.notna(count) else np.nan,
                       selected_recall=probability[is_target].sum()/len(expected)
                       if expected and pd.notna(count) else np.nan)
            for k in (5, 10):
                row[f'Recall_at_{k}'] = (ranking.worst_rank.le(k) & ranking.KEGG_ID.isin(expected)).sum()/len(expected) if expected else np.nan
            cross.append(row)
            if donor == contrast:
                met = method_metrics(group, {p.replace('map', 'KP_') for p in expected})
                metrics.append({**row, **met, 'row_type': 'contrast'})
    cross = pd.DataFrame(cross)
    metrics = pd.DataFrame(metrics)
    summaries = []
    for (dataset, contrast, method), group in cross.groupby(GROUP):
        own = group[group.reference_contrast.eq(contrast)].iloc[0]
        other = group[~group.reference_contrast.eq(contrast) & group.r.gt(0)]
        result = {key: own[key] for key in GROUP + ['r', 'n_selected']}
        for column in ('AP_full', 'AP_selected'):
            vals = other[column]
            result.update({column: own[column], f'{column}_other_n': vals.count(),
                           f'{column}_other_median': vals.median() if vals.notna().any() else np.nan,
                           f'{column}_other_min': vals.min(), f'{column}_other_max': vals.max()})
            result[f'{column}_gain'] = own[column] - result[f'{column}_other_median']
        summaries.append(result)
    summaries = pd.DataFrame(summaries)
    macro = pd.DataFrame([aggregate(metrics, ds, method) for ds in contrasts.index for method in methods])
    aps = ['AP_full', 'AP_at_10', 'AP_selected']
    ap_macro = metrics.groupby(['dataset', 'method'])[aps].agg(['mean', 'count'])
    ap_macro.columns = ['MAP_full', 'n_AP_full', 'MAP_at_10', 'n_AP_at_10', 'MAP_selected', 'n_AP_selected']
    macro = macro.merge(ap_macro.reset_index(), on=['dataset', 'method'], validate='one_to_one')
    assert metrics.loc[metrics.r.eq(0), aps+['Recall_at_5', 'Recall_at_10']].isna().all().all()
    assert metrics.loc[metrics.r.gt(0) & metrics.n_selected.eq(0), 'AP_selected'].eq(0).all()
    return metrics, macro, cross, summaries


def recall_sensitivity(ranks):
    rows = []
    for (dataset, method), group in ranks.groupby(['dataset', 'method']):
        row = dict(dataset=dataset, method=method, n_expected=len(group))
        for k in (5, 10):
            probability = ((k-group.best_rank+1)/(group.worst_rank-group.best_rank+1)).clip(0, 1).fillna(0)
            row[f'micro_Recall_at_{k}'] = group[f'top{k}'].fillna(False).mean()
            row[f'tie_expected_micro_Recall_at_{k}'] = probability.mean()
            row[f'tie_expected_macro_Recall_at_{k}'] = probability.groupby(group.contrast).mean().mean()
            row[f'random75_Recall_at_{k}'] = k/75
        rows.append(row)
    return pd.DataFrame(rows)



def recall_supplement(cross):
    pairs, retrieval, reassignment = [], [], []
    for (dataset, method), group in cross.groupby(['dataset', 'method']):
        for k in (5, 10):
            # Preserve the supplementary recall reassignment across all saved rankings.
            matrix = (group[group.r.gt(0)].pivot(index='reference_contrast', columns='contrast',
                                                values=f'Recall_at_{k}'))
            own = matrix.columns.get_indexer(matrix.index)
            rows = np.arange(len(own))
            values = matrix.to_numpy()
            matched = values[rows, own]
            other = (values.sum(axis=1)-matched)/(values.shape[1]-1)
            gain = matched-other
            assignments = np.array(list(permutations(range(values.shape[1]), len(own))))
            null_means = values[rows, assignments].mean(axis=1)
            for i, contrast in enumerate(matrix.index):
                retrieval.append(dict(dataset=dataset, method=method, contrast=contrast, k=k,
                                      recall=matched[i], other_mean=other[i], gain=gain[i]))
                for j, donor in enumerate(matrix.columns):
                    if donor != contrast:
                        pairs.append(dict(dataset=dataset, method=method, contrast=contrast, donor=donor,
                                          k=k, gain_pp=100*(matched[i]-values[i,j]),
                                          own_recall=matched[i], donor_recall=values[i,j]))
            reassignment.append(dict(dataset=dataset, method=method, k=k, n=len(own),
                                     median_recall=np.median(matched), macro_recall=matched.mean(),
                                     median_gain=np.median(gain), mean_gain=gain.mean(),
                                     min_gain=gain.min(), max_gain=gain.max(), assignments=len(assignments),
                                     fraction_macro_at_least_observed=np.mean(null_means >= matched.mean()-1e-12)))
    return dict(recall_pairwise_gain=pd.DataFrame(pairs), recall_contrast_retrieval=pd.DataFrame(retrieval),
                recall_reassignment=pd.DataFrame(reassignment))


def main(out):
    from plot import plot
    sys.path.insert(0, str(ROOT / 'scripts_benchmarking/final_comparison'))
    from supplementary import Book

    scores = load_scores()
    frozen_score_rows = len(scores)
    v1 = drf_v1_scores(scores)
    scores = pd.concat([scores, v1], ignore_index=True)
    selections = select(scores)
    scores['selection_probability'] = pd.concat([x[2] for x in selections.values()])
    is_drf_sensitivity = scores.method.isin(DRF_V1_SENSITIVITY)
    sensitivity_scores = scores[is_drf_sensitivity]
    sensitivity_selections = {key: value for key, value in selections.items() if key[2] in DRF_V1_SENSITIVITY}
    scores = scores[~is_drf_sensitivity]
    selections = {key: value for key, value in selections.items() if key[2] not in DRF_V1_SENSITIVITY}
    panel = set(scores[KEY].itertuples(index=False, name=None))
    reference = load_reference(panel)
    out.mkdir(parents=True, exist_ok=True)
    methods = pd.DataFrame([
        dict(method=method, label=dict(zip(METHODS, LABELS)).get(method, method),
             selection_kind=kind, selection_criterion=rule)
        for method, (kind, rule) in CRITERIA.items()
    ])
    save(methods, out/'methods.csv')
    sources = [SCORES, *DELTA_TABLES, ANNOTATION, DRF_V1_SOURCE, *SOURCES]
    sources += [native_file(ds, method) for ds in ('Gerosa', 'Ishii') for method in NATIVE]
    for ds, contrast in scores[['dataset','contrast']].drop_duplicates().itertuples(index=False, name=None):
        sources.extend(production_files(ds, contrast))
    before = {str(path.relative_to(ROOT)): sha(path) for path in sources}
    directory = out/'inclusive'
    figures = directory/'figures'
    figures.mkdir(parents=True, exist_ok=True)
    metrics, macro, cross, summaries = evaluate(scores, selections, reference)
    ranks = scores.merge(reference[KEY].assign(reference_positive=True), how='left', on=KEY,
                         validate='many_to_one')
    ranks['reference_positive'] = ranks.reference_positive.eq(True)
    assert len(ranks) == 12*75*len(ALL_METHODS)
    tables = dict(reference=reference, rankings=ranks, expected_pathway_ranks=ranks[ranks.reference_positive],
                  per_contrast=metrics, dataset_summary=macro, cross_reference=cross,
                  cross_reference_summary=summaries,
                  recall_sensitivity=recall_sensitivity(ranks[ranks.reference_positive]),
                  **recall_supplement(cross))
    detail, frequency_map = frequency_comparison(ranks, reference)
    expected = metrics.set_index(GROUP).AP_full
    np.testing.assert_allclose(detail.set_index(GROUP).AP_full.reindex(expected.index),
                               expected, rtol=0, atol=1e-14)
    filtered = out / 'frequency_filtered'
    filtered.mkdir(exist_ok=True)
    retained = reference[~reference.KEGG_ID.isin(frequent_pathways(reference))]
    save(retained, filtered / 'reference.csv')
    save(detail, filtered / 'per_contrast.csv')
    save(frequency_map, filtered / 'dataset_summary.csv')
    notes = [('Panel B', f'Remove reference pathways found in at least {FREQUENCY_THRESHOLD} other '
                  'Gerosa or Ishii contrasts from both the reference and the ranking. Both MAP values '
                  'use the same contrasts with nonempty filtered references.')]
    extra_metrics, extra_macro, extra_cross, extra_summary = evaluate(
        sensitivity_scores, sensitivity_selections, reference, methods=DRF_V1_SENSITIVITY)
    extra_ranks = sensitivity_scores.merge(reference[KEY].assign(reference_positive=True), how='left',
                                           on=KEY, validate='many_to_one')
    extra_ranks['reference_positive'] = extra_ranks.reference_positive.eq(True)
    extra_dir = directory/'drf_v1_sensitivity'
    extra_dir.mkdir(exist_ok=True)
    extra_tables = {
        'rankings': ('DPFA v1 sensitivity rankings', extra_ranks),
        'per_contrast': ('DPFA v1 sensitivity contrast', extra_metrics),
        'dataset_summary': ('DPFA v1 sensitivity summary', extra_macro),
        'cross_reference': ('DPFA v1 sensitivity cross ref', extra_cross),
        'cross_reference_summary': ('DPFA v1 sensitivity cross sum', extra_summary),
    }
    book = Book(directory/'inclusive_supplement.xlsx')
    for name, table in tables.items():
        save(table, directory/f'{name}.csv')
    book.table('Summary', read(directory/'dataset_summary.csv'))
    for name in tables:
        if name != 'dataset_summary':
            book.table(name.replace('_', ' ').capitalize(), read(directory/f'{name}.csv'))
    book.table('Frequency ap', read(filtered / 'per_contrast.csv'))
    book.table('Frequency map', read(filtered / 'dataset_summary.csv'))
    for name, (sheet, table) in extra_tables.items():
        save(table, extra_dir/f'{name}.csv')
        book.table(sheet, read(extra_dir/f'{name}.csv'))
    book.table('Selection criteria', methods)
    book.finish(notes + [
        ('AP denominator', 'All positives in the target reference. Unranked or unselected positives contribute zero. References with zero positives yield NA.'),
        ('Ties', 'Average AP over all tie orders. Top-10 averages over prefixes of the boundary tie. Recall@5/10 and AP@10 use the inherited complete-block rule.'),
        ('Selection probability', 'Native flags equal 0 or 1. Boundary tie probabilities are sampled uniformly without replacement. NA indicates unavailable selection.'),
        ('Cross-reference', 'Each ranking or selection is fixed for its source contrast and scored against every reference in its dataset. Own AP minus the median of other positive references is the AP gain.'),
        ('Panel', 'All 75 KEGG maps per contrast and method. The r-DPFA ranking retains its original missing values.'),
        ('DPFA v1 + ORA', 'Original DRF applied to saved fluxes. The background contains reactions active in at least one condition. Raw p-values rank all 75 pathways, with p = 1 for zero hits. Selection requires BH q < 0.05 across all 75 and at least one hit.'),
        ('DPFA v1 thresholds', 'The main comparison uses 20%. The sensitivity sheets contain 25%, 50%, and 75%.'),
        ('scCellFie sensitivity', 'Absolute mean difference supplied as a supplementary ranking; main results use absolute median difference.'),
    ])
    book.proof()
    labels = dict(zip(METHODS, LABELS))
    plot(figures, 'Inclusive', metrics, macro, frequency_map, labels)
    plot(filtered / 'figures', 'Frequency-filtered', detail, frequency_map, None, labels)
    assert before == {path: sha(ROOT/path) for path in before}
    (out/'verification.json').write_text(json.dumps(dict(
        status='PASS', input_sha256=before, frozen_score_rows=frozen_score_rows,
        drf_v1_score_rows=len(v1),
        pairs={'Inclusive': reference.groupby('dataset').size().to_dict(),
               'Frequency-filtered': retained.groupby('dataset').size().to_dict()},
        model_optimisations=0,
    ), indent=2)+'\n')


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    main(parser.parse_args().output)
