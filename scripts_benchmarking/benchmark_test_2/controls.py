"""Re-evaluate Benchmark Test 2 with standard GS-DFA ORA and zero Minor weights."""
import argparse
import json
from pathlib import Path
import sys
import warnings

import numpy as np
import pandas as pd

from analyze import (
    ANNOTATION, GROUP, OUT, ROOT, SCORES, DELTA_TABLES, evaluate, load_scores, native_file,
    ora, production_files, rank_scores, read, save, select, sha,
)
from core import GS_NATIVE, GS_ORA
from reference import KEY, SOURCES, load_reference

sys.path.insert(0, str(ROOT))
from dpfa.utils.flux_utils import classify_canberra_magnitude
from dpfa.working_values import T_Y

FULL = 'DPFA'
NO_MINOR = 'r-DPFA without Minor'
PAIRS = {GS_ORA: GS_NATIVE, NO_MINOR: FULL}
GS_INPUTS = ROOT / 'results/main_init'
CONTRAST = ['dataset', 'contrast']


def gsdfa_files(dataset, contrast):
    return [GS_INPUTS / dataset.lower() / 'gsdfa' / contrast / f'{table}.csv'
            for table in ('reactions', 'pathways')]


def gsdfa_ora(panel, memberships, reaction_path, pathway_path):
    reactions = read(reaction_path).set_index('reaction_id', verify_integrity=True)
    tested = set(reactions.index[np.isfinite(reactions.p)])
    hits = set(reactions.index[reactions.called])
    assert tested and hits <= tested
    native = read(pathway_path).set_index('pathway_id', verify_integrity=True)
    for row in panel.itertuples():
        members = memberships[row.pathway_id]
        assert len(members) == native.at[row.pathway, 'SetSize']
        assert len(members & hits) == native.at[row.pathway, 'ListReactions']
    enrichment = ora(memberships, tested, hits, empty_pathway_p=1.0)
    assert enrichment.p_value.notna().all()
    assert enrichment.loc[enrichment.n_hits.eq(0), 'p_value'].eq(1).all()
    return panel[KEY + ['pathway_id', 'pathway']].merge(
        enrichment, on='pathway_id', validate='one_to_one',
    ).assign(
        method=GS_ORA, score=lambda d: -d.p_value, score_zero=lambda d: d.score.eq(0),
        score_kind='Negative raw hypergeometric p-value',
        n_active=lambda d: d.n_members, n_native_family=len(enrichment),
        pathway_call=lambda d: (d.adjusted_p_value.lt(.05) & d.n_hits.gt(0)).astype('boolean'),
        n_native_pathway_calls=lambda d: int(d.pathway_call.sum()),
        tested=True, structurally_available=True, status='tested', call_kind='native',
        call_criterion='BH q < 0.05 across all 75 pathways and hits > 0',
    )


def without_minor(panel, annotation, drf_path, summary_path):
    drf = read(drf_path)
    assert drf.reaction_id.is_unique
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore', message='DRF background is numerically compatible with zero')
        current, _ = classify_canberra_magnitude(drf[['reaction_id', 'flux_control', 'flux_experimental']])
    assert current.reaction_id.equals(drf.reaction_id)
    np.testing.assert_allclose(current.u_r, drf.u_r, atol=1e-12, rtol=0)
    minor = current.DRF_class.eq('Minor')
    reactions = drf.assign(minor=minor, minor_u=drf.u_r.where(minor, 0),
                           keep_u=drf.u_r.where(~minor, 0))
    members = reactions.assign(pathway=lambda d: d.Pathways.str.split('; ')).explode('pathway').merge(
        annotation, on=['reaction_id', 'pathway'], validate='one_to_one',
    )
    sums = members.groupby('pathway_id').agg(
        sum_u=('u_r', 'sum'), minor_contribution=('minor_u', 'sum'),
        n_minor=('minor', 'sum'), retained_ydev=('keep_u', 'sum'),
    )
    result = panel.join(sums, on='pathway_id')
    production = read(summary_path).set_index('Pathways', verify_integrity=True)
    np.testing.assert_allclose(result.score, result.pathway.map(production.Y_dev), atol=2e-14, rtol=0)
    ranked = result.score.notna()
    np.testing.assert_allclose(result.loc[ranked, 'score'], result.loc[ranked, 'sum_u'], atol=2e-14, rtol=0)
    result['baseline_ydev'] = result.score
    # Keep frozen scores verbatim where the ablation removes no contribution.
    changed = ranked & result.minor_contribution.gt(0)
    result.loc[changed, 'score'] = result.loc[changed, 'retained_ydev']
    assert result.loc[ranked, 'score'].ge(0).all()
    baseline_call = result.pathway_call.fillna(False)
    result['pathway_call'] = result.score.ge(T_Y).astype('boolean').where(result.pathway_call.notna())
    assert not (result.pathway_call.fillna(False) & ~baseline_call).any()
    return result.drop(columns=['sum_u', 'retained_ydev']).assign(
        method=NO_MINOR, score_zero=lambda d: d.score.eq(0),
        n_native_pathway_calls=int(result.pathway_call.sum()),
        score_kind='Y_dev with the current Minor reaction weights set to zero',
        call_criterion=f'Y_dev without Minor >= {T_Y:g}',
    )


def compare(frame, keys, columns):
    rows = []
    for method, baseline in PAIRS.items():
        revised = frame[frame.method.eq(method)][keys + columns]
        original = frame[frame.method.eq(baseline)][keys + columns]
        changes = revised.merge(original, on=keys, suffixes=('', '_baseline'), validate='one_to_one')
        for col in columns:
            changes[f'delta_{col}'] = changes[col] - changes[f'{col}_baseline']
        rows.append(changes.assign(method=method, baseline=baseline))
    return pd.concat(rows, ignore_index=True)


def main(out):
    scores = load_scores()
    reference_panel = set(scores[KEY].itertuples(index=False, name=None))
    reference = load_reference(reference_panel)
    sources = [SCORES, *DELTA_TABLES, ANNOTATION, *SOURCES]
    # The existing selection helper also checks the dFVA and scCellFie saved calls.
    sources += [native_file(ds, method) for ds in ('Gerosa', 'Ishii')
                for method in ('paired dFVA + ORA', 'scCellFie')]
    panel = scores[scores.method.eq(FULL)]
    inputs = {(dataset, contrast): (*gsdfa_files(dataset, contrast), *production_files(dataset, contrast))
              for dataset, contrast in panel.groupby(CONTRAST).groups}
    sources += [path for paths in inputs.values() for path in paths]
    sources += [OUT / 'inclusive' / f'{name}.csv'
                for name in ('dataset_summary', 'per_contrast')]
    before = {str(path.relative_to(ROOT)): sha(path) for path in sources}
    annotation = read(ANNOTATION)
    memberships = annotation.groupby('pathway_id').reaction_id.agg(set).to_dict()
    additions = []
    for (dataset, contrast), group in panel.groupby(CONTRAST):
        reaction_path, pathway_path, drf_path, summary_path = inputs[dataset, contrast]
        additions.append(rank_scores(gsdfa_ora(group, memberships, reaction_path, pathway_path)))
        additions.append(rank_scores(without_minor(group, annotation, drf_path, summary_path)))
    augmented = pd.concat([scores, *additions], ignore_index=True)
    assert augmented.groupby(GROUP).size().eq(75).all()
    methods = [GS_NATIVE, GS_ORA, FULL, NO_MINOR]
    selections = {key: value for key, value in select(augmented).items() if key[2] in methods}

    out.mkdir(parents=True, exist_ok=True)
    revised = augmented[augmented.method.isin(PAIRS)]
    save(revised, out / 'rankings.csv')
    map_cols = ['MAP_full', 'MAP_selected', 'MAP_at_10', 'Recall_at_5', 'Recall_at_10', 'n_AP_full']
    ap_cols = ['AP_full', 'AP_selected', 'AP_at_10', 'n_selected']
    metrics, macro, _, _ = evaluate(augmented, selections, reference, methods=methods)
    for actual, name, keys, columns in (
        (macro, 'dataset_summary', ['dataset', 'method'], map_cols),
        (metrics, 'per_contrast', GROUP, ap_cols),
    ):
        baseline = read(OUT / 'inclusive' / f'{name}.csv')
        expected = baseline[baseline.method.isin(PAIRS.values())].set_index(keys)[columns].sort_index()
        observed = actual[actual.method.isin(PAIRS.values())].set_index(keys)[columns].sort_index()
        pd.testing.assert_frame_equal(observed, expected, check_dtype=False, atol=1e-14, rtol=0)
    save(compare(macro, ['dataset'], map_cols).assign(reference='Inclusive'), out / 'map_comparison.csv')
    save(compare(metrics, CONTRAST, ap_cols).assign(reference='Inclusive'), out / 'per_contrast.csv')
    assert before == {path: sha(ROOT / path) for path in before}
    (out / 'verification.json').write_text(json.dumps(dict(
        status='PASS', baseline_methods_reproduced=list(PAIRS.values()), input_sha256=before,
        n_contrasts=len(inputs), n_control_ranking_rows=len(revised), model_optimisations=0,
    ), indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT / 'controls')
    main(parser.parse_args().output)
