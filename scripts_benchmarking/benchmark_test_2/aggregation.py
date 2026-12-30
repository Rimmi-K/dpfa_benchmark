"""Unchanged macro aggregation reused by Strict-19."""
import numpy as np
import pandas as pd

def aggregate(t,dataset,method,excluded=None):
    q=t[(t.dataset==dataset)&(t.method==method)]
    if excluded is not None:q=q[q.contrast!=excluded]
    eligible=q[q.n_expected_eligible>0]
    r={'dataset':dataset,'method':method,'row_type':'macro','contrast':'ALL_EVALUABLE',
       'n_contrasts':len(q),'n_evaluable_contrasts':len(eligible),
       'n_metric_valid_contrasts':int(eligible.Recall_at_5.notna().sum()),
       'n_expected_total':int(q.n_expected_total.sum()),'n_expected_eligible':int(q.n_expected_eligible.sum()),
       'n_expected_ranked':int(q.n_expected_ranked.sum()),'n_expected_called':q.n_expected_called.sum(min_count=len(q)),
       'n_pathway_calls':q.n_pathway_calls.sum(min_count=len(q)),'n_native_pathway_calls':q.n_native_pathway_calls.sum(min_count=len(q)),'coverage':q.coverage.mean(),
       'expected_coverage':q.n_expected_ranked.sum()/q.n_expected_eligible.sum() if q.n_expected_eligible.sum() else np.nan,
       'evaluation_status':'Evaluable' if len(eligible) and eligible.Recall_at_5.notna().all() else 'Incomplete',
       'n_structurally_available':q.n_structurally_available.sum(),'n_rankable':q.n_rankable.sum()}
    for k in (5,10):
        r[f'Recall_at_{k}']=eligible[f'Recall_at_{k}'].mean() if len(eligible) and eligible[f'Recall_at_{k}'].notna().all() else np.nan
        r[f'recovered_at_{k}']=int(eligible[f'recovered_at_{k}'].sum())
    return r
