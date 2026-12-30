"""scCellFie package calculations with an explicit E. coli/bulk adaptation.

Uses author functions for thresholds, gene scores, reaction activities, pathway
means and (Gerosa only) differential tests. KEGG sets are custom task surrogates,
not the human/mouse functional task database. No flux prediction is claimed.
"""
import argparse
import importlib.metadata as metadata
import importlib
import os
os.environ.setdefault('NUMBA_CACHE_DIR', '/tmp/dpfa-new-methods-numba')
os.environ.setdefault('MPLCONFIGDIR', '/tmp/dpfa-new-methods-mpl')

import anndata as ad
import cobra
import numpy as np
import pandas as pd
import sccellfie
from sccellfie.expression import get_sccellfie_dataset_threshold
from sccellfie.gene_score import compute_gene_scores
from sccellfie.reaction_activity import compute_reaction_activity
from sccellfie.metabolic_task import compute_mt_score
from sccellfie.stats.differential_analysis import pairwise_differential_analysis

from common import (ROOT, HERE, RESULTS, DATASETS, write, manifest, assert_unchanged,
                    save_json, pathway_inputs, expression_inputs)


def changes(scores, observations, control, condition, feature_kind):
    a = scores.loc[observations.condition.eq(control)]
    b = scores.loc[observations.condition.eq(condition)]
    mean_a, mean_b = a.mean(), b.mean()
    t = pd.DataFrame({'activity_control': mean_a, 'activity_condition': mean_b})
    t['mean_difference'] = mean_b - mean_a
    t['median_diff'] = b.median() - a.median()
    # Never substitute the author's finite sentinel (300) for division by zero.
    positive = (mean_a > 0) & (mean_b > 0)
    t['log2FC'] = np.nan
    t.loc[positive, 'log2FC'] = np.log2(mean_b[positive] / mean_a[positive])
    t['log2FC_status'] = np.where(positive, 'defined', 'zero_activity_no_finite_log2FC')
    t['n_control'], t['n_condition'] = len(a), len(b)
    t['p_value'], t['adjusted_p_value'] = np.nan, np.nan
    t['test_statistic'], t['cohens_d'] = np.nan, np.nan
    t['test_status'] = 'not_tested_single_profile_per_condition'
    if len(a) >= 2 and len(b) >= 2:
        selected = observations.condition.isin([control, condition])
        test_adata = ad.AnnData(scores.loc[selected].copy(), obs=observations.loc[selected].copy())
        native = pairwise_differential_analysis(test_adata, groupby='condition', order=[control, condition])
        native = native.set_index('feature').reindex(t.index)
        for dest, source in [('p_value', 'p_value'), ('adjusted_p_value', 'adj_p_value'),
                             ('test_statistic', 'test_statistic'), ('cohens_d', 'cohens_d')]:
            t[dest] = native[source]
        assert np.allclose(t.median_diff, native.median_diff)
        assert np.allclose(t.loc[positive, 'log2FC'], native.loc[positive, 'log2FC'])
        t['test_status'] = 'author_Wilcoxon_rank_sum_BH_per_contrast_and_feature_family'
    t['called'] = pd.array([pd.NA] * len(t), dtype='boolean')
    tested = t.adjusted_p_value.notna()
    t.loc[tested, 'called'] = (t.loc[tested, 'adjusted_p_value'] < .05).values
    t['feature_kind'] = feature_kind
    t.index.name = 'feature'
    return t.reset_index()


def run(dataset, output):
    out = output / dataset / 'sccellfie'
    out.mkdir(parents=True, exist_ok=True)
    spec = DATASETS[dataset]
    expr, obs, expression_paths = expression_inputs(dataset)
    sets, names, annotation_paths = pathway_inputs()
    model_path = ROOT / 'data/iJO1366.json'
    sources = expression_paths + annotation_paths + [model_path, HERE/'common.py', __file__]
    for name in ['gene_score', 'reaction_activity', 'metabolic_task',
                 'expression.thresholds', 'stats.differential_analysis']:
        sources.append(importlib.import_module('sccellfie.' + name).__file__)
    before = manifest(sources)
    model = cobra.io.load_json_model(str(model_path))
    measured = set(expr.columns)
    coverage, gprs = [], {}
    for reaction in model.reactions:
        genes = {g.id for g in reaction.genes}
        missing = genes - measured
        valid = bool(genes) and not missing
        if valid:
            gprs[reaction.id] = reaction.gpr
        coverage.append(dict(reaction_id=reaction.id, n_gpr_genes=len(genes),
                             n_measured_genes=len(genes & measured), missing_genes=';'.join(sorted(missing)),
                             included=valid, status='included' if valid else
                             ('no_GPR' if not genes else 'incomplete_measured_GPR')))
    genes = sorted({g.id for r in model.reactions if r.id in gprs for g in r.genes})
    full_adata = ad.AnnData(expr.copy(), obs=obs.copy())
    thresholds, threshold_stats = get_sccellfie_dataset_threshold(
        full_adata, gene_set=genes, organism='ecoli', target_sum=None,
        random_state=0, return_stats=True, verbose=False)
    thresholds = thresholds.loc[genes]
    assert (thresholds.values > 0).all() and np.isfinite(thresholds.values).all()
    data = full_adata[:, genes].copy()
    compute_gene_scores(data, thresholds)
    compute_reaction_activity(data, gprs, use_specificity=True, disable_pbar=True)
    activities = data.reactions.to_df()
    assert np.isfinite(activities.values).all()
    # Pathway activity is calculated by the package's task-mean function using
    # the fixed benchmark memberships. Coverage remains an explicit output.
    membership = pd.DataFrame(0, index=sorted(sets), columns=activities.columns, dtype=int)
    pathway_coverage = []
    for pid, members in sets.items():
        available = members & set(activities.columns)
        membership.loc[pid, sorted(available)] = 1
        pathway_coverage.append(dict(pathway_id=pid, KEGG_ID='map'+pid[3:], pathway=names[pid],
                                     n_members=len(members), n_scored=len(available),
                                     coverage=len(available)/len(members)))
    compute_mt_score(data, membership, verbose=False)
    tasks = data.metabolic_tasks.to_df()
    # The native routine drops all-zero tasks. Preserve them as valid zeros;
    # sets without any scored reactions remain NA, rather than fabricated zero.
    tasks = tasks.reindex(columns=sorted(sets))
    for pid in sets:
        if membership.loc[pid].sum() > 0 and pid not in data.metabolic_tasks.var_names:
            tasks[pid] = 0.
    for pid in tasks:
        members = membership.columns[membership.loc[pid].eq(1)]
        if len(members):
            assert np.allclose(tasks[pid], activities[members].mean(axis=1))
    write(expr, out/'expression_linear_by_sample.csv', index=True)
    write(obs, out/'samples.csv', index=True)
    write(thresholds, out/'gene_thresholds.csv', index=True)
    write(pd.DataFrame(coverage), out/'reaction_coverage.csv')
    write(pd.DataFrame(pathway_coverage), out/'pathway_coverage.csv')
    write(activities, out/'reaction_activity_by_sample.csv', index=True)
    write(tasks, out/'pathway_activity_by_sample.csv', index=True)
    write(membership, out/'custom_kegg_task_by_reaction.csv', index=True)
    reaction_tables, pathway_tables = [], []
    for condition in spec['conditions'][1:]:
        contrast = condition + '_vs_' + spec['control']
        reaction = changes(activities, obs, spec['control'], condition, 'reaction_activity')
        pathway = changes(tasks.dropna(axis=1, how='all'), obs, spec['control'], condition,
                          'custom_KEGG_pathway_mean_activity')
        # Reintroduce uncovered pathways with explicit unavailable status.
        pathway = pd.DataFrame({'feature': sorted(sets)}).merge(pathway, how='left', on='feature')
        pathway['pathway'] = pathway.feature.map(names)
        pathway['structurally_available'] = pathway.feature.map(membership.sum(axis=1)).gt(0)
        for t in [reaction, pathway]:
            t.insert(0, 'contrast', contrast)
            t.insert(0, 'dataset', dataset)
        write(reaction, out/'contrasts'/contrast/'reactions.csv')
        write(pathway, out/'contrasts'/contrast/'pathways.csv')
        reaction_tables.append(reaction)
        pathway_tables.append(pathway)
    write(pd.concat(reaction_tables, ignore_index=True), out/'reaction_changes.csv')
    write(pd.concat(pathway_tables, ignore_index=True), out/'pathway_changes.csv')
    assert_unchanged(before)
    save_json(before, out/'input_manifest.json')
    save_json(dict(method='scCellFie', version=metadata.version('scCellFie'), dataset=dataset,
                   adaptation='iJO1366 GPR; custom KEGG pathway task surrogates; bulk microarray profiles',
                   thresholds='author dataset threshold, target_sum=None; already normalized linear expression',
                   smoothing=False, specificity=True, incomplete_GPR='excluded; missing genes never imputed',
                   gene_scores='native', reaction_activities='native',
                   pathway_memberships='custom benchmark KEGG sets, not validated metabolic tasks',
                   n_samples=len(obs), n_conditions=len(spec['conditions']), n_genes=len(genes),
                   n_reactions=len(activities.columns), n_pathways_available=int(membership.sum(axis=1).gt(0).sum()),
                   threshold_percentiles={str(k):float(v) for k,v in threshold_stats['percentiles'].items()},
                   inference='Gerosa: rank-sum/BH on supplied replicates; Ishii: descriptive effects only',
                   flux_units=False, input_files_unchanged=True), out/'run_metadata.json')
    print(dataset, len(activities.columns), 'reactions;', len(tasks.columns), 'KEGG sets', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dataset', choices=list(DATASETS)+['all'], default='all')
    parser.add_argument('--output', type=__import__('pathlib').Path, default=RESULTS)
    args = parser.parse_args()
    for ds in DATASETS if args.dataset == 'all' else [args.dataset]:
        run(ds, args.output.resolve())
