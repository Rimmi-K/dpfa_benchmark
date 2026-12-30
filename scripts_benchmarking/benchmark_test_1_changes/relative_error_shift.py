"""Descriptive comparative NAE minus pooled two-state input NAE on identical rows."""
from pathlib import Path
from scipy.stats import spearmanr
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parents[2] / 'results_benchmarking'


def calculate(read_csv=pd.read_csv, *, include_contributions=False):
    out = BASE / 'b1/changes'
    states = read_csv(BASE / 'b1/states/state_flux_reaction_level.csv').set_index(['Dataset','Context','Indicator'])
    dpfa = read_csv(out/'dpfa_reactions.csv')
    gs = read_csv(out/'gsdfa_native_fc.csv')
    rows = []
    contributions = []

    def record(ds, contrast, method, metric, indicators, p, m, predicted, target):
        input_errors = np.abs(p-m)
        input_num = input_errors.sum()
        input_den = np.abs(m).sum()
        score_errors = np.abs(predicted-target)
        score_num = score_errors.sum()
        score_den = np.abs(target).sum()
        first = input_num/input_den if input_den else np.nan
        second = score_num/score_den if score_den else np.nan
        rows.append(dict(dataset=ds,contrast=contrast,method=method,metric=metric,n=len(target),
                         input_numerator=input_num,input_denominator=input_den,
                         comparative_numerator=score_num,comparative_denominator=score_den,
                         NAE_input=first,NAE_comparative=second,delta_NAE=second-first,
                         Spearman_rho=spearmanr(predicted,target).statistic))

        if include_contributions:
            input_contribution = input_errors.sum(axis=1)/input_den
            score_contribution = np.asarray(score_errors)/score_den
            delta = score_contribution-input_contribution
            np.testing.assert_allclose(
                [input_contribution.sum(),score_contribution.sum(),delta.sum()],
                [first,second,second-first],rtol=0,atol=1e-12)
            contributions.append(pd.DataFrame(dict(
                dataset=ds, contrast=contrast, method=method, metric=metric,
                indicator=indicators.to_numpy(), input_denominator=input_den,
                comparative_denominator=score_den, NAE_input_contribution=input_contribution,
                NAE_comparative_contribution=score_contribution, delta_r=delta,
                delta_NAE=second-first)))

    for (ds,ct),g in dpfa.loc[dpfa.included_test2].groupby(['Dataset','Contrast']):
        ctrl,exp = ct.split(' -> ')
        parts = [states.loc[[(ds,state,r) for r in g.Reaction]] for state in [ctrl,exp]]
        p = np.column_stack([v.Predicted for v in parts])
        m = g[['MFA_control','MFA_condition']].to_numpy()
        np.testing.assert_allclose(m,np.column_stack([v.MFA for v in parts]))
        for metric in ['Cr','Cr_adj']:
            record(ds,ct,'DPFA',metric,g.Reaction,p,m,g[metric+'_model'],g[metric+'_MFA'])
        for metric,model,target in [('log2FC',np.log2(abs(p[:,1]/p[:,0])),np.log2(abs(m[:,1]/m[:,0]))),
                                    ('delta_v',p[:,1]-p[:,0],m[:,1]-m[:,0])]:
            record(ds,ct,'tINIT+pFBA',metric,g.Reaction,p,m,model,target)

    sampling = read_csv(BASE.parent/'inputs/b1/state_estimates.csv')
    sampling = sampling[sampling.Method.eq('GS-DFA sampling-derived flux estimate')].set_index(
        ['Dataset','State','Indicator'], verify_integrity=True)
    for (ds,ct),g in gs.loc[gs.Comparison_status.eq('included')].groupby(['Dataset','Contrast']):
        exp,ctrl = ct.split('_vs_')
        parts = [sampling.loc[[(ds,state,r) for r in g.Reaction]] for state in [ctrl,exp]]
        assert all(v.status.eq('included').all() for v in parts)
        m = g[['MFA_control','MFA_condition']].to_numpy()
        np.testing.assert_allclose(m,np.column_stack([v.MFA for v in parts]))
        p = np.column_stack([v.Predicted for v in parts])
        record(ds,ct,'GS-DFA','FC',g.Reaction,p,m,g.GS_DFA_FC_aligned,g.MFA_FC)
    result=pd.DataFrame(rows)
    assert np.isfinite(result[['NAE_input','NAE_comparative','delta_NAE']]).all().all()
    if include_contributions:
        return result, pd.concat(contributions, ignore_index=True)
    return result

def main():
    result = calculate()
    result.drop(columns='Spearman_rho').to_csv(BASE / 'b1/changes/relative_error_shift.csv',index=False)
    print(result.groupby(['dataset','method','metric']).delta_NAE.agg(['median',lambda v:(v<0).sum()]))

if __name__=='__main__':
    main()
