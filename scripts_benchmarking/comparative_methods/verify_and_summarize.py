"""Validate saved outputs, including independent full COBRApy FVA, and summarize."""
import argparse
import inspect
from pathlib import Path
import time

import cobra
from cobra.flux_analysis import flux_variability_analysis
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from common import (RESULTS, DATASETS, sha, save_json, write, assert_unchanged,
                    model_paths, pathway_inputs, bh)


def verify_states(output):
    checks = []
    for dataset in DATASETS:
        for condition, model_path in model_paths(dataset).items():
            path = output / dataset / 'dfva'/'states'/(condition+'_fva.csv')
            if not path.exists():
                continue
            cache_path = output/'verification'/'independent_FVA'/dataset/(condition+'.json')
            reference_path = cache_path.with_suffix('.csv')
            signature = dict(model_sha256=sha(model_path), cameo_result_sha256=sha(path),
                             verifier_sha256=sha(__file__), cobra_version=cobra.__version__,
                             cobra_fva_source_sha256=sha(inspect.getsourcefile(flux_variability_analysis)))
            if cache_path.exists() and reference_path.exists():
                cached = __import__('json').loads(cache_path.read_text())
                if all(cached.get(k) == v for k,v in signature.items()) and cached.get('status') == 'PASS' \
                        and cached['independent_result_sha256'] == sha(reference_path):
                    checks.append(cached)
                    continue
            started = time.monotonic()
            model = cobra.io.load_json_model(str(model_path))
            model.solver = 'glpk'
            independent = flux_variability_analysis(model, fraction_of_optimum=1., processes=1)
            native = pd.read_csv(path, index_col='reaction_id', float_precision='round_trip')
            present = native.model_present.astype(bool)
            assert set(native.index[present]) == set(r.id for r in model.reactions)
            assert (native.loc[~present, ['lower_bound', 'upper_bound']] == 0).all().all()
            expected = independent[['minimum', 'maximum']].to_numpy()
            actual = native.loc[independent.index, ['lower_bound', 'upper_bound']].to_numpy()
            assert np.isfinite(expected).all()
            np.testing.assert_allclose(actual, expected, rtol=1e-8, atol=5e-6)
            check = dict(dataset=dataset, condition=condition, status='PASS',
                         n_reactions_compared=len(independent),
                         max_absolute_difference=float(np.abs(actual-expected).max()),
                         seconds=time.monotonic()-started, **signature)
            write(independent, reference_path, index=True)
            check['independent_result_sha256'] = sha(reference_path)
            save_json(check, cache_path)
            checks.append(check)
            print('Independent full FVA verified:', dataset, condition, flush=True)
    write(pd.DataFrame(checks), output/'verification'/'independent_FVA_checks.csv')
    return checks


def verify_sccellfie(output, dataset):
    base = output / dataset / 'sccellfie'
    metadata = __import__('json').loads((base/'run_metadata.json').read_text())
    assert_unchanged(__import__('json').loads((base/'input_manifest.json').read_text()))
    observations = pd.read_csv(base/'samples.csv', index_col=0)
    activities = pd.read_csv(base/'reaction_activity_by_sample.csv', index_col=0, float_precision='round_trip')
    tasks = pd.read_csv(base/'pathway_activity_by_sample.csv', index_col=0, float_precision='round_trip')
    membership = pd.read_csv(base/'custom_kegg_task_by_reaction.csv', index_col=0)
    for pid in tasks:
        members = membership.columns[membership.loc[pid].eq(1)]
        if len(members):
            np.testing.assert_allclose(tasks[pid], activities[members].mean(axis=1), atol=1e-12)
        else:
            assert tasks[pid].isna().all()
    assert np.isfinite(activities.values).all() and (activities.values >= 0).all()
    assert len(observations) == (24 if dataset == 'gerosa' else 6)
    assert observations.condition.value_counts().eq(3 if dataset == 'gerosa' else 1).all()
    summary = []
    control = DATASETS[dataset]['control']
    for family, scores, key in [('reaction', activities, 'feature'), ('pathway', tasks, 'feature')]:
        t = pd.read_csv(base/(family+'_changes.csv'), float_precision='round_trip')
        assert not t.duplicated(['contrast', key]).any()
        for contrast, group in t.groupby('contrast'):
            condition = contrast.split('_vs_')[0]
            a = scores.loc[observations.condition.eq(control)].mean()
            b = scores.loc[observations.condition.eq(condition)].mean()
            group = group.set_index(key)
            np.testing.assert_allclose(group.activity_control, a.reindex(group.index), atol=1e-12)
            np.testing.assert_allclose(group.activity_condition, b.reindex(group.index), atol=1e-12)
            np.testing.assert_allclose(group.mean_difference, (b-a).reindex(group.index), atol=1e-12)
            if dataset == 'ishii':
                assert group[['p_value', 'adjusted_p_value', 'called']].isna().all().all()
            else:
                np.testing.assert_allclose(group.adjusted_p_value, bh(group.p_value), atol=1e-14)
            if family == 'pathway':
                reactions = pd.read_csv(base/'reaction_changes.csv')
                r = reactions[reactions.contrast.eq(contrast)]
                summary.append(dict(method='scCellFie custom Ecoli', dataset=dataset, contrast=contrast,
                    n_reactions=len(r), n_pathways=len(group), n_reaction_changes=int(r.mean_difference.abs().gt(1e-6).sum()),
                    n_called_reactions=int(r.called.fillna(False).astype(bool).sum()) if dataset == 'gerosa' else np.nan,
                    n_called_pathways=int(group.called.fillna(False).astype(bool).sum()) if dataset == 'gerosa' else np.nan,
                    min_pathway_adjusted_p=group.adjusted_p_value.min(),
                    effect='reaction/pathway activity differences',
                    statistical_inference='rank_sum_BH' if dataset == 'gerosa' else 'not_tested_single_profile'))
    return summary, metadata


def verify_dfva(output, dataset):
    base = output / dataset / 'dfva'
    metadata = __import__('json').loads((base/'run_metadata.json').read_text())
    assert_unchanged(__import__('json').loads((base/'input_manifest.json').read_text()))
    t = pd.read_csv(base/'reaction_changes.csv', float_precision='round_trip')
    p = pd.read_csv(base/'pathway_changes_ora.csv', float_precision='round_trip')
    assert not t.duplicated(['contrast', 'reaction_id']).any()
    assert not p.duplicated(['contrast', 'pathway_id']).any()
    sets, _, _ = pathway_inputs()
    summary = []
    for contrast, group in t.groupby('contrast'):
        np.testing.assert_allclose(group.possible_delta_lower, group.lower_condition-group.upper_control, atol=1e-12)
        np.testing.assert_allclose(group.possible_delta_upper, group.upper_condition-group.lower_control, atol=1e-12)
        np.testing.assert_allclose(group.native_gap.abs(), group.signed_separation.abs(), atol=1e-12)
        geometric = np.maximum(0, np.maximum(group.lower_condition-group.upper_control,
                                             group.lower_control-group.upper_condition))
        np.testing.assert_allclose(group.native_gap.abs(), geometric, atol=1e-12)
        assert group.disjoint.equals(group.signed_separation.abs().gt(1e-6))
        pt = p[p.contrast.eq(contrast)]
        universe = set(group.loc[group.included_for_pathway_ORA, 'reaction_id'])
        hits = set(group.loc[group.included_for_pathway_ORA & group.disjoint, 'reaction_id'])
        for row in pt.itertuples():
            members = sets[row.pathway_id] & universe
            assert row.n_eligible == len(members) and row.n_disjoint == len(members & hits)
        recalculated = hypergeom.sf(pt.n_disjoint-1, pt.n_universe, pt.n_eligible, pt.n_hits)
        np.testing.assert_allclose(pt.p_value, recalculated, atol=1e-14)
        np.testing.assert_allclose(pt.adjusted_p_value, bh(pt.p_value), atol=1e-14)
        summary.append(dict(method='paired dFVA cameo + derived ORA', dataset=dataset, contrast=contrast,
            n_reactions=len(group), n_pathways=len(pt), n_reaction_changes=int(group.disjoint.sum()),
            n_called_reactions=np.nan, n_called_pathways=int(pt.called.sum()),
            min_pathway_adjusted_p=pt.adjusted_p_value.min(),
            effect='nonoverlap of feasible flux intervals', statistical_inference='derived_pathway_ORA_BH'))
    return summary, metadata


def main(output, states_only):
    checks = verify_states(output)
    if states_only:
        print('Available states independently verified:', len(checks))
        return
    assert len(checks) == 14, 'Not all cameo state calculations are available'
    summaries, runs = [], []
    for dataset in DATASETS:
        for verifier in [verify_sccellfie, verify_dfva]:
            rows, metadata = verifier(output, dataset)
            summaries.extend(rows)
            runs.append(metadata)
    table = pd.DataFrame(summaries)
    assert len(table) == 24
    write(table, output/'comparative_summary.csv')
    save_json(dict(status='PASS', datasets=['gerosa', 'ishii'], contrasts_per_method=12,
                   independent_full_FVA_states=14,
                   independent_full_FVA_reactions=sum(c['n_reactions_compared'] for c in checks),
                   independent_FVA_max_absolute_difference=max(c['max_absolute_difference'] for c in checks),
                   independent_FVA_tolerance={'atol':5e-6,'rtol':1e-8},
                   all_input_manifests_verified=True, n_summary_rows=len(table),
                   scCellFie_BH_and_mean_effects_verified=True,
                   dfva_geometry_and_derived_ORA_verified=True,
                   existing_benchmark_modified=False, runs=runs), output/'verification.json')
    print(table.to_string(index=False))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=RESULTS)
    parser.add_argument('--states-only', action='store_true')
    args = parser.parse_args()
    main(args.output.resolve(), args.states_only)
