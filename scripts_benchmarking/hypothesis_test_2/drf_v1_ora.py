"""Evaluate DRF v1 + ORA on the saved Hypothesis Test 2 scenarios."""

from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from analyze import OUT, Runs, Scenario
from build_method_sets import hypergeom_table
from scripts_benchmarking.drf_v1 import HIT_CATEGORIES, THRESHOLDS, classify
from tf_common import INFORMATIVE, ORA_FDR


def calculate(out: Path):
    fluxes = pd.read_csv(out / 'fluxes.csv', index_col='reaction_id', float_precision='round_trip')
    scenarios = pd.read_csv(out / 'scenarios.csv')
    saved_scores = pd.read_csv(out / 'pathway_scores.csv')
    control = fluxes['control (k = 1)']
    runs = Runs()
    summaries, pathway_scores = [], []

    for row in scenarios.loc[scenarios.feasible].itertuples(index=False):
        experiment = fluxes[f'k = {row.k}, {row.variant}']
        current = Scenario(control, experiment).table.set_index('reaction_id').DRF_class
        active = set(current.index)
        assert len(active) == row.n_active
        saved = saved_scores.loc[saved_scores.k.eq(row.k) & saved_scores.variant.eq(row.variant)]
        saved = saved.set_index('Pathways', verify_integrity=True)
        pathways = saved.index.tolist()

        current_hits = set(current.index[current.isin(INFORMATIVE)])
        current_ora = hypergeom_table(runs.db, pathways, active, current_hits)
        for observed, expected in [('n_background', 'n_active'), ('n_hits', 'ora_n_hits'),
                                   ('pval', 'ora_p'), ('FDR', 'ora_FDR')]:
            pd.testing.assert_series_equal(current_ora[observed], saved[expected], check_names=False,
                                           rtol=1e-13, atol=1e-15)
        case = dict(k=row.k, variant=row.variant)
        summaries.append(dict(**case, method='Current DRF + ORA', threshold=None,
                              n_active=len(active), n_differential=len(current_hits),
                              differential_fraction=len(current_hits) / len(active),
                              n_selected_pathways=int(current_ora.FDR.lt(ORA_FDR).sum())))

        for threshold in THRESHOLDS:
            categories = classify(control, experiment, threshold)
            hits = set(categories.index[categories.isin(HIT_CATEGORIES)])
            assert hits <= active
            ora = hypergeom_table(runs.db, pathways, active, hits)
            called = ora.FDR.lt(ORA_FDR) & ora.n_hits.gt(0)
            summaries.append(dict(**case, method='DRF v1 + ORA', threshold=threshold,
                                  n_active=len(active), n_differential=len(hits),
                                  differential_fraction=len(hits) / len(active),
                                  n_selected_pathways=int(called.sum()),
                                  **{f'n_{c.lower()}': int(categories.loc[current.index].eq(c).sum())
                                     for c in (*HIT_CATEGORIES, 'Unchanged')}))
            pathway_scores.append(ora.assign(**case, threshold=threshold, selected=called).reset_index())

    pd.DataFrame(summaries).to_csv(out / 'drf_ora_scenarios.csv', index=False)
    pd.concat(pathway_scores, ignore_index=True).to_csv(out / 'drf_v1_pathway_scores.csv', index=False)


if __name__ == '__main__':
    calculate(Path(OUT))
