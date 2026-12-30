"""Trace each retained DPFA comparison back to its two matched state estimates."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def paired_errors(axis1a, axis1b):
    states = pd.read_csv(axis1a / 'state_flux_reaction_level.csv').set_index(
        ['Dataset', 'Context', 'Indicator'], verify_integrity=True)
    reactions = pd.read_csv(axis1b / 'dpfa_reactions.csv')
    records = []
    for row in reactions.loc[reactions.included_test2].itertuples():
        control, condition = row.Contrast.split(' -> ')
        pair = states.loc[[(row.Dataset, c, row.Reaction) for c in (control, condition)]]
        model = pair.Predicted.abs().to_numpy()
        observed = pair.MFA.abs().to_numpy()
        if not (np.all(model > 0) and np.all(observed > 0)):
            raise ValueError(f'Undefined log ratio for {row.Reaction} in {row.Contrast}')
        np.testing.assert_allclose(observed, np.abs([row.MFA_control, row.MFA_condition]))
        log_errors = np.log2(model / observed)
        scores = [np.diff(v).item()/v.sum() for v in (model, observed)]
        np.testing.assert_allclose(scores, [row.Cr_model, row.Cr_MFA], atol=1e-8)
        log_fc_model = np.log2(model[1]/model[0])
        log_fc_mfa = np.log2(observed[1]/observed[0])
        baseline_error = abs(row.Cr_model-row.Cr_adj_MFA)
        adjusted_error = abs(row.Cr_adj_model-row.Cr_adj_MFA)
        records.append(dict(dataset=row.Dataset, contrast=row.Contrast, indicator=row.Reaction,
                            log_fc_model=log_fc_model, log_fc_mfa=log_fc_mfa,
                            log_fc_abs_error=abs(log_fc_model-log_fc_mfa),
                            baseline_absolute_error=baseline_error, adjusted_absolute_error=adjusted_error,
                            delta_absolute_error=adjusted_error-baseline_error,
                            log2_error_control=log_errors[0], log2_error_condition=log_errors[1],
                            log2_fold_change_error=log_errors[1]-log_errors[0],
                            Cr_error=scores[0]-scores[1], Cr_adj_error=row.Cr_adj_model-row.Cr_adj_MFA))
    panel = pd.DataFrame(records)
    panel.to_csv(axis1b / 'paired_state_change_errors.csv', index=False)

    groups = panel.groupby(['dataset','contrast'])
    summary = groups.agg(n=('indicator','size'), baseline_MAE=('baseline_absolute_error','mean'),
                         adjusted_MAE=('adjusted_absolute_error','mean'),
                         delta_MAE=('delta_absolute_error','mean'), logFC_MAE=('log_fc_abs_error','mean'))
    summary['logFC_rho'] = [g.log_fc_model.corr(g.log_fc_mfa, method='spearman') for _,g in groups]
    np.testing.assert_allclose(summary.delta_MAE, summary.adjusted_MAE-summary.baseline_MAE, atol=1e-14)
    summary.to_csv(axis1b/'baseline_comparison.csv')
    fig, axes = plt.subplots(3,2,figsize=(11,8),layout='constrained')
    for column,(dataset,group) in enumerate(summary.groupby(level='dataset')):
        conditions = [s.split(' -> ')[1] for s in group.index.get_level_values('contrast')]
        for row,(metric,label) in enumerate([('logFC_rho','Spearman ρ · log₂FC'),
                                             ('logFC_MAE','MAE · log₂FC'),
                                             ('delta_MAE','ΔMAE · adjusted target')]):
            ax = axes[row,column]
            ax.bar(conditions,group[metric],color='#39749b')
            ax.axhline(0,color='.4',lw=.8)
            ax.set_ylabel(label)
            ax.tick_params(axis='x',rotation=35)
            if row==0: ax.set_title(dataset)
        if summary.xs(dataset).delta_MAE.abs().max()==0:
            axes[2,column].set_ylim(-.05,.05)
    for row in axes:
        lo=min(ax.get_ylim()[0] for ax in row)
        hi=max(ax.get_ylim()[1] for ax in row)
        for ax in row: ax.set_ylim(lo,hi)
    for ext in ['pdf','png','svg']:
        fig.savefig(axis1b/'figures'/f'baseline_comparison.{ext}',dpi=250)
    plt.close(fig)


if __name__ == '__main__':
    root = Path(__file__).resolve().parents[2] / 'results_benchmarking'
    paired_errors(root / 'b1/states', root / 'b1/changes')
