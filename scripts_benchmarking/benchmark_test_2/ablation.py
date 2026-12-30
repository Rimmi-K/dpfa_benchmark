"""Recover the uncentred response from the saved production DRF and memberships."""
from pathlib import Path

import numpy as np
import pandas as pd

from core import rank_scores

ROOT = Path(__file__).resolve().parents[2]
PRODUCTION = ROOT / 'results/main_init'
UNCENTRED = 'Uncentred r-DPFA'
EPSILON = 1e-6


def production_files(dataset, contrast):
    folder = PRODUCTION / dataset.lower() / "dpfa" / contrast / "supplementary"
    return folder / "drf.csv", folder / "pathways.csv"


def raw_scores(dataset, contrast, original, annotation):
    drf_path, dev_path = production_files(dataset, contrast)
    drf = pd.read_csv(drf_path, float_precision='round_trip').set_index('reaction_id', verify_integrity=True)
    saved_dev = pd.read_csv(dev_path, float_precision='round_trip').set_index('Pathways', verify_integrity=True)
    control = drf.flux_control.abs()
    experiment = drf.flux_experimental.abs()
    assert np.isfinite(drf[['flux_control', 'flux_experimental']]).all().all()
    both = control.ge(EPSILON) & experiment.ge(EPSILON)
    same_direction = np.sign(drf.flux_control).eq(np.sign(drf.flux_experimental))
    continuous = both & same_direction
    reversed_ = both & ~same_direction
    c_r = (experiment[continuous] - control[continuous]) / (experiment[continuous] + control[continuous])
    np.testing.assert_allclose(c_r, drf.loc[continuous, 'C_r'], rtol=0, atol=2e-15)
    tolerance = 2 * EPSILON / (control[continuous] + experiment[continuous])
    np.testing.assert_allclose(tolerance, drf.loc[continuous, 'C_r_tolerance'], rtol=0, atol=2e-15)
    differential = (drf.C_r_minus.gt(4*np.finfo(float).eps) |
                    drf.C_r_plus.lt(-4*np.finfo(float).eps))
    included = continuous & differential
    assert reversed_.equals(drf.DRF_class.eq('Reversed'))
    assert (continuous & ~differential).equals(drf.DRF_class.eq('Unchanged'))
    assert drf.DRF_class.eq('On').equals(control.lt(EPSILON) & experiment.ge(EPSILON))
    assert drf.DRF_class.eq('Off').equals(control.ge(EPSILON) & experiment.lt(EPSILON))
    expected = drf.DRF_class.eq('Expected')
    assert not (expected & ~included).any()
    reactions = drf.assign(n_reversed=reversed_.astype(int),
                           n_reversed_original_drf=drf.DRF_category.eq('Reversed').astype(int),
                           n_continuous=included.astype(int),
                           n_expected_included=expected.astype(int), abs_C_raw=drf.C_r.abs().where(included, 0))
    # A reaction can occur in multiple pathways. Each pair is unique.
    memberships = reactions.reset_index().assign(pathway=lambda d: d.Pathways.str.split('; ')).explode('pathway')
    members = memberships.merge(annotation, on=['reaction_id', 'pathway'], validate='one_to_one')
    parts = ['n_reversed', 'n_reversed_original_drf', 'n_continuous', 'n_expected_included', 'abs_C_raw']
    counts = members.groupby('pathway_id').agg(
        **{col: (col, 'sum') for col in parts},
        n_reactions=('reaction_id', 'size'), sum_u=('u_r', 'sum'),
    )
    audit = original.set_index('pathway_id')[['dataset', 'contrast', 'KEGG_ID', 'pathway', 'score', 'rank']]
    audit = audit.rename(columns={'score': 'Y_dev', 'rank': 'rank_dev'}).join(counts).fillna(
        dict.fromkeys(parts + ['n_reactions', 'sum_u'], 0))
    count_cols = ['n_reactions', 'n_reversed', 'n_reversed_original_drf', 'n_continuous', 'n_expected_included']
    audit[count_cols] = audit[count_cols].astype(int)
    audit = audit.join(saved_dev[['Y_dev', 'n_reversed', 'n_reactions', 'n_expected']]
                       .add_suffix('_production'), on='pathway')
    np.testing.assert_allclose(audit.Y_dev, audit.Y_dev_production, rtol=0, atol=2e-14)
    measured = audit.Y_dev.notna()
    for col, observed in [('n_reversed_production', 'n_reversed'),
                          ('n_reactions_production', 'n_reactions'), ('n_expected_production', 'n_expected_included'),
                          ('Y_dev_production', 'sum_u')]:
        np.testing.assert_allclose(audit.loc[measured, col], audit.loc[measured, observed], rtol=0, atol=2e-14)
    assert audit.n_reversed.equals(audit.n_reversed_original_drf)
    audit['Y_raw'] = audit.n_reversed + audit.abs_C_raw
    raw = audit.reset_index()[['dataset', 'contrast', 'pathway_id', 'KEGG_ID', 'pathway', 'Y_raw']]
    raw = raw.rename(columns={'Y_raw': 'score'}).assign(
        method=UNCENTRED, tested=True, structurally_available=True, status='tested',
        pathway_call=pd.NA, score_zero=lambda d: d.score.eq(0),
        score_kind='Reversed count plus sum of absolute uncentred C_r',
        call_kind='external_matched_top_n', call_criterion='matched Top-N',
    )
    raw = rank_scores(raw)
    audit['rank_raw'] = raw.set_index('pathway_id')['rank']
    audit['drf_source'] = str(drf_path.relative_to(ROOT))
    audit['dev_source'] = str(dev_path.relative_to(ROOT))
    return raw, audit.drop(columns='sum_u').reset_index()
