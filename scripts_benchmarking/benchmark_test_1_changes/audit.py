"""Benchmark Test 1 — reaction changes mathematical audit from immutable saved predictions, no solvers or DPFA imports."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import shutil

os.environ.setdefault('MPLCONFIGDIR', '/tmp/dpfa_axis1b_native_audit_mpl')
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, rankdata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=next(p for p in Path(__file__).resolve().parents if (p/'DPFA').is_dir() and (p/'scripts_benchmarking').is_dir())
BASE = ROOT / 'results_benchmarking'
DEST = BASE / 'b1/changes/dpfa_diagnostics'
OLD = ROOT / 'inputs/h1'
APPROVED = ROOT / 'inputs/b1'
METHODS = ['tINIT+pFBA', 'E-Flux2', 'SPOT', 'METAFlux', 'DeltaFBA', 'Zero-change']
ORDER = {'Gerosa': ['Acetate', 'Fructose', 'Galactose', 'Gluconate', 'Glycerol', 'Pyruvate', 'Succinate'],
         'Ishii': ['pgi', 'zwf', 'rpe', 'pgm', 'WT_0_7']}
GUARD = 1e-6  # inherited numerical sign guard, not a biological-effect threshold
manifest = {}


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p, **kw):
    p = Path(p)
    manifest[str(p.relative_to(ROOT))] = sha(p)
    return pd.read_csv(p, float_precision='round_trip', **kw)


def save(t, name):
    t.to_csv(DEST / name, index=False, na_rep='NA', float_format='%.17g', lineterminator='\n')


def sign(a):
    return np.where(np.abs(a) <= GUARD, 0, np.sign(a))


def metrics(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    assert np.isfinite(x).all() and np.isfinite(y).all()
    n = len(x)
    denominator = float(np.abs(x).sum())
    out = dict(N=n, MAE=np.abs(y-x).mean() if n else np.nan,
               NAE=np.abs(y-x).sum()/denominator if denominator > 0 else np.nan,
               NAE_denominator=denominator, Zero_change_NAE=1. if denominator > 0 else np.nan,
               Spearman_rho=np.nan, Direction_agreement=np.mean(sign(x)==sign(y)) if n else np.nan,
               N_both_nonzero=int(((sign(x)!=0)&(sign(y)!=0)).sum()),
               Direction_agreement_both_nonzero=np.nan, slope=np.nan, intercept=np.nan, R2=np.nan)
    nz = (sign(x)!=0)&(sign(y)!=0)
    if nz.any():
        out['Direction_agreement_both_nonzero'] = np.mean(sign(x[nz]) == sign(y[nz]))
    if n >= 2 and np.ptp(x) > 0:
        a, b = np.linalg.lstsq(np.column_stack([np.ones(n), x]), y, rcond=None)[0]
        out.update(slope=b, intercept=a)
        if np.ptp(y) > 0:
            out.update(Spearman_rho=spearmanr(x, y).statistic,
                       R2=1.-np.square(y-a-b*x).sum()/np.square(y-y.mean()).sum())
    return out


def method_audit():
    rows = [dict(Method='tINIT+pFBA', Actual_Axis1B_quantity='delta_v = v_condition - v_control',
                 Native_or_derived='benchmark-derived input flux difference; not native DPFA score',
                 Experimental_reference='delta_v_MFA, mmol/gDW/h', Implementation_status='Correct supplementary reconstruction check; relabel plot row as tINIT+pFBA (input Δv)',
                 Metrics='MAE, NAE, Spearman, OLS; optional direction agreement',
                 Scale_comparability='Physical flux-change scale; retain existing units/mapping/common panels',
                 Code='results_benchmarking/axis1_final_diagnostics/scripts/analyze.py'),
            dict(Method='DPFA', Actual_Axis1B_quantity='saved production C_r and C_adj',
                 Native_or_derived='native production outputs; not recomputed',
                 Experimental_reference='C_r_MFA=(v_B-v_A)/(|v_B|+|v_A|); C_adj_MFA=f(C_r_MFA,C_mu)',
                 Implementation_status='C_adj correctly implemented in approved native branch; missing standalone C_r metrics added on identical panel',
                 Metrics='MAE, NAE, Spearman, sign agreement, OLS; paired panel for C_r/C_adj',
                 Scale_comparability='Dimensionless; 130 retained pairs have positive experimental and mapped model fluxes; signed/magnitude definitions coincide here',
                 Code='DPFA/utils/flux_utils.py:248-305; scripts_benchmarking/benchmark_test_1_changes/analyze.py')]
    for name in ['E-Flux2', 'SPOT', 'METAFlux']:
        rows.append(dict(Method=name, Actual_Axis1B_quantity='difference of saved scaled state fluxes; separately DPFA-transformed C_adj',
                         Native_or_derived='both are benchmark-derived; native output is the state flux vector',
                         Experimental_reference='delta_v_MFA for flux differences; growth-centred C_adj_MFA for labelled transform supplement',
                         Implementation_status='Numerical comparison valid conditionally on mapping/scale; existing transform is explicitly non-native and remains supplementary',
                         Metrics='MAE/NAE/Spearman for delta_v; existing MAE/Spearman/sign/OLS for derived C_adj',
                         Scale_comparability='State vectors independently uptake-scaled before differencing; comparable units but unequal model constraints; C_adj transform is not native method validation',
                         Code='scripts_benchmarking/axis1_expression_methods.py; scripts_benchmarking/benchmark_test_1_changes/analyze.py'))
    rows += [dict(Method='DeltaFBA', Actual_Axis1B_quantity='native differential flux delta_v',
                  Native_or_derived='native direct delta output; approved Benchmark Test 1 growth-corrected case retained',
                  Experimental_reference='delta_v_MFA', Implementation_status='Valid native physical-scale check; no C_r/C_adj without identifiable v_A and v_B',
                  Metrics='MAE, NAE, Spearman, sign agreement, OLS',
                  Scale_comparability='mmol/gDW/h; original author and approved corrected solution limits retained',
                  Code='inputs/b1/change_reaction_level.csv'),
             dict(Method='GS-DFA', Actual_Axis1B_quantity='native KS/FDR and FC=(mean_ctrl-mean_exp)/abs(mean_ctrl+mean_exp); older NAE uses sampling-mean delta_v',
                  Native_or_derived='FC/KS/FDR native to saved port; sampling-mean delta_v is auxiliary, not native GS-DFA statistic',
                  Experimental_reference='FC_MFA=(v_ctrl-v_condition)/abs(v_ctrl+v_condition); no matched MFA distribution for KS/FDR',
                  Implementation_status='Added separate descriptive saved-FC check with orientation alignment; no KS/FDR calibration or common C_adj scale',
                  Metrics='MAE, NAE, Spearman and matching decrease-positive FC signs only on own valid panel; no pooled cross-statistic ranking',
                  Scale_comparability='Same FC operator after orientation correction; FC can exceed ±1 under reversals and differs from DPFA magnitude Canberra',
                  Code='scripts_benchmarking/axis2_gsdfa.py:58-95,140-155')]
    table = pd.DataFrame(rows)
    save(table, 'BENCHMARK_TEST_1_CHANGES_METHOD_AUDIT.csv')
    return table


def dpfa():
    data = read(OLD / 'mfa_changes.csv')
    previous = read(APPROVED / 'reference/native_metrics.csv')
    assert len(data) == 295 and not data.duplicated(['Dataset', 'Contrast', 'Indicator']).any()
    allrows, stats, rankchecks, backgrounds, sourcechecks, tieexamples = [], [], [], [], [], []
    raw_g = read(ROOT / 'data/Ecoli_Gerosa2015/Fluxomics/13cmfa.csv', header=1, index_col=0)
    raw_i = read(ROOT / 'data/Ecoli_ishii/Fluxomics/ishii_fluxome.csv').set_index('measured_reaction')
    panel_meta = read(OLD / 'mfa_states.csv').set_index(['Dataset','State','Indicator'])
    for (ds, contrast), t in data.groupby(['Dataset', 'Contrast'], sort=False):
        ctrl, cond = t.Control.iloc[0], t.Condition.iloc[0]
        drfpath = ROOT / 'inputs/main/tinit' / ds.lower() / f'{cond}_vs_{ctrl}' / 'drf.csv'
        drf = read(drfpath).set_index('reaction_id')
        mu_a, mu_b = ((float(raw_g.at['Growth_rate', ctrl]), float(raw_g.at['Growth_rate', cond]))
                      if ds == 'Gerosa' else (.2, .7 if cond == 'WT_0_7' else .2))
        c_mu = (mu_b-mu_a)/(mu_b+mu_a)
        assert np.allclose(t.C_mu, c_mu, atol=1e-12)
        assert len(drf.C_tilde.dropna().unique()) == 1
        model_background = float(drf.C_tilde.dropna().iloc[0])
        assert np.allclose(t.C_tilde_production, model_background, atol=0, rtol=0)
        backgrounds.append(dict(Dataset=ds, Contrast=contrast, Growth_control=mu_a, Growth_condition=mu_b,
                                C_mu=c_mu, Production_background=model_background,
                                Model_background_source=str(drfpath.relative_to(ROOT)),
                                Experimental_background_source='Gerosa Growth_rate raw CSV' if ds=='Gerosa' else 'Ishii approved chemostat dilution rates; RF/KO 0.2, WT_0_7 0.7 h^-1'))
        for row in t.itertuples():
            a, b = row.MFA_control, row.MFA_condition
            for state, saved in [(ctrl, a), (cond, b)]:
                source_indicator = panel_meta.loc[(ds,state,row.Indicator), 'Source_indicator']
                raw_value = pd.to_numeric(raw_g.at[source_indicator,state] if ds=='Gerosa' else raw_i.at[source_indicator,state], errors='coerce')
                if ds=='Ishii':
                    raw_value = raw_value / 100.
                assert np.isclose(saved, raw_value, equal_nan=True, atol=1e-12, rtol=0), 'MFA source/units mismatch'
            with np.errstate(invalid='ignore', divide='ignore'):
                experimental_c = np.divide(b-a, abs(b)+abs(a))
                experimental_adj = np.divide(experimental_c-c_mu, 1.-experimental_c*c_mu)
            assert np.isclose(experimental_c, row.C_r_MFA_signed, equal_nan=True, atol=1e-12)
            assert np.isclose(experimental_adj, row.C_adj_MFA, equal_nan=True, atol=1e-12)
            mc, madj = row.C_r_model_production, row.C_adj_model_production
            rid = row.Model_reaction_ID
            for col, value in [('C_r', mc), ('C_adj', madj)]:
                if np.isfinite(value):
                    assert rid in drf.index and value == drf.at[rid, col], 'Production value changed or incorrectly mapped'
            if row.included_test2:
                assert a > 0 and b > 0 and row.Model_control > 0 and row.Model_condition > 0
                assert np.isfinite([mc, madj, row.C_r_MFA_signed, row.C_adj_MFA]).all()
            sourcechecks.append(dict(Dataset=ds, Contrast=contrast, Indicator=row.Indicator,
                                     Included=row.included_test2, C_r_exact_saved_match=True if np.isfinite(mc) else pd.NA,
                                     C_adj_exact_saved_match=True if np.isfinite(madj) else pd.NA,
                                     Production_source=str(drfpath.relative_to(ROOT))))
            for quantity, model, experiment in [('C_r', mc, row.C_r_MFA_signed), ('C_adj', madj, row.C_adj_MFA)]:
                allrows.append(dict(Dataset=ds, Contrast=contrast, Control=ctrl, Condition=cond,
                                    Method='DPFA', Quantity=quantity, Origin='native_saved_production',
                                    Indicator=row.Indicator, Mapping=row.Mapping, Model_reaction_ID=rid,
                                    Model_value=model, MFA_value=experiment, Included=bool(row.included_test2),
                                    Exclusion_reason='' if row.included_test2 else row.comparison_status,
                                    Production_C_r=mc, Production_C_adj=madj, Production_background=model_background,
                                    Experimental_background_C_mu=c_mu, MFA_control=a, MFA_condition=b,
                                    Source=str(drfpath.relative_to(ROOT))))
        z = t[t.included_test2]
        old = previous[previous.Dataset.eq(ds) & previous.Contrast.eq(contrast)].iloc[0]
        adj_metrics = metrics(z.C_adj_MFA, z.C_adj_model_production)
        for name in ['N', 'MAE', 'Spearman_rho', 'Direction_agreement']:
            assert np.isclose(adj_metrics[name], old[name], equal_nan=True, atol=1e-12)
        for quantity, x, y in [('C_r', z.C_r_MFA_signed, z.C_r_model_production),
                               ('C_adj', z.C_adj_MFA, z.C_adj_model_production)]:
            stats.append(dict(Dataset=ds, Contrast=contrast, Condition=cond, Method='DPFA', Quantity=quantity,
                              Panel='paired_native_Cr_Cadj', N_total=len(t), N_excluded=len(t)-len(z),
                              **metrics(x, y)))
        r = dict(Dataset=ds, Contrast=contrast)
        for tag, x, y in [('MFA', z.C_r_MFA_signed, z.C_adj_MFA),
                          ('Model', z.C_r_model_production, z.C_adj_model_production)]:
            r[f'{tag}_rank_positions_changed'] = int((rankdata(x) != rankdata(y)).sum())
            r[f'{tag}_unique_C_r'] = len(np.unique(x))
            r[f'{tag}_unique_C_adj'] = len(np.unique(y))
        r.update(Spearman_C_r=metrics(z.C_r_MFA_signed, z.C_r_model_production)['Spearman_rho'],
                 Spearman_C_adj=adj_metrics['Spearman_rho'])
        rankchecks.append(r)
        changed = rankdata(z.C_r_model_production) != rankdata(z.C_adj_model_production)
        for rr in z[changed].itertuples():
            tieexamples.append(dict(Dataset=ds, Contrast=contrast, Indicator=rr.Indicator,
                                    Production_C_r=rr.C_r_model_production, Production_C_adj=rr.C_adj_model_production,
                                    Explanation='Exact float rank changes when nearly equal C_r values collapse to an identical saved C_adj; no rank correction applied'))
    allrows = pd.DataFrame(allrows)
    assert allrows.Included.sum() == 260
    assert allrows[allrows.Included].groupby(['Dataset','Contrast','Quantity']).Indicator.apply(set).groupby(level=[0,1]).apply(lambda z: z.iloc[0] == z.iloc[1]).all()
    save(allrows, 'dpfa_native_reaction_level.csv')
    stats = pd.DataFrame(stats)
    save(stats, 'dpfa_native_metrics_by_contrast.csv')
    save(pd.DataFrame(rankchecks), 'centering_rank_diagnostics.csv')
    save(pd.DataFrame(tieexamples), 'centering_tie_examples.csv')
    save(pd.DataFrame(backgrounds), 'background_verification.csv')
    save(pd.DataFrame(sourcechecks), 'production_value_verification.csv')
    save(allrows[~allrows.Included].groupby(['Dataset', 'Contrast', 'Quantity', 'Exclusion_reason']).size().reset_index(name='N'), 'dpfa_exclusions.csv')
    return data, stats


def comparators(data):
    # DeltaFBA remains on its native physical delta scale. No C denominator is invented.
    native = read(APPROVED / 'change_reaction_level.csv')
    delta = native[native.Method.eq('DeltaFBA') & native.Scenario.eq('corrected')].copy()
    oldmetrics = read(APPROVED / 'change_metrics.csv')
    rows = []
    for (ds, context), t in delta.groupby(['Dataset', 'Context'], sort=False):
        for tag, keep in [('method_maximal', t.status.eq('included')), ('common', t.primary_common_panel)]:
            z = t[keep]
            old = oldmetrics[oldmetrics.Method.eq('DeltaFBA') & oldmetrics.Dataset.eq(ds) & oldmetrics.Context.eq(context) &
                             oldmetrics.Scenario.eq('corrected') & oldmetrics.Panel.eq(tag)].iloc[0]
            met = metrics(z.MFA, z.Predicted)
            for name in ['N', 'MAE', 'NAE', 'Spearman_rho']:
                assert np.isclose(met[name], old[name], equal_nan=True, atol=1e-12)
            rows.append(dict(Dataset=ds, Contrast=context, Method='DeltaFBA', Quantity='native_delta_v', Panel=tag,
                             N_total=len(t), N_excluded=len(t)-len(z), **met))
    save(pd.DataFrame(rows), 'deltafba_native_delta_metrics.csv')
    save(delta, 'deltafba_native_reaction_level.csv')

    # Read the GS-DFA *saved* FC, not a new FC of full sample means.
    gs_rows = []
    sampling_states = read(BASE.parent/'inputs/b1/state_estimates.csv')
    gs_label = 'GS-DFA sampling-derived flux estimate'
    for ds, t in data.groupby('Dataset', sort=False):
        panelpath = ROOT / f'results/main_init/{ds.lower()}/gsdfa/panel_calls.csv'
        panel = read(panelpath)
        rxcache = {}
        for rr in t.itertuples():
            context = f'{rr.Condition}_vs_{rr.Control}'
            terms = [(s.strip().lstrip('-'), -1 if s.strip().startswith('-') else 1) for s in rr.Mapping.split('|')]
            # Canonical audit corrects Ishii orientation; Gerosa input already has -RPI.
            lookup = panel[panel.transition.eq(context)]
            if len(terms) == 1:
                rid, orientation = terms[0]
                q = lookup[lookup.mapping.str.lstrip('-').eq(rid)]
            else:
                orientation = 1
                q = lookup[lookup.mapping.eq(rr.Mapping)]
            assert len(q) == 1, (ds, context, rr.Indicator)
            q = q.iloc[0]
            saved_fc = q.FC
            if len(terms) == 1 and np.isfinite(saved_fc):
                if context not in rxcache:
                    rxcache[context] = read(panelpath.parent / context / 'reactions.csv').set_index('reaction_id')
                assert saved_fc == rxcache[context].at[terms[0][0], 'FC']
            aligned_fc = orientation * saved_fc
            a, b = rr.MFA_control, rr.MFA_condition
            with np.errstate(invalid='ignore', divide='ignore'):
                fc_mfa = np.divide(a-b, abs(a+b))
            reasons = []
            if not np.isfinite([a,b]).all():
                reasons.append('missing_MFA_pair')
            elif not np.isfinite(fc_mfa):
                reasons.append('zero_MFA_FC_denominator')
            if not bool(q.tested) or not np.isfinite(saved_fc):
                reasons.append('native_FC_not_tested_or_nonfinite')
            for state in [rr.Control, rr.Condition]:
                zz = sampling_states[sampling_states.Dataset.eq(ds) & sampling_states.State.eq(state) &
                                     sampling_states.Method.eq(gs_label) & sampling_states.Indicator.eq(rr.Indicator)]
                assert len(zz) == 1
                if zz.iloc[0].status != 'included':
                    reasons.append('saved_sampling_mapping_' + state + ':' + zz.iloc[0].status)
            gs_rows.append(dict(Dataset=ds, Contrast=context, Indicator=rr.Indicator, Mapping=rr.Mapping,
                                Method='GS-DFA', Quantity='saved_native_FC_orientation_aligned',
                                FC_saved=saved_fc, Orientation_multiplier=orientation, Model_value=aligned_fc,
                                MFA_value=fc_mfa, MFA_control=a, MFA_condition=b,
                                Included=not reasons, Exclusion_reason=';'.join(dict.fromkeys(reasons)),
                                Native_tested=bool(q.tested), Native_call=bool(q.called), Native_adjusted_p=q.padj,
                                Source=str(panelpath.relative_to(ROOT))))
    gs = pd.DataFrame(gs_rows)
    save(gs, 'gsdfa_native_fc_reaction_level.csv')
    gsmet = []
    for (ds, context), t in gs.groupby(['Dataset', 'Contrast'], sort=False):
        z = t[t.Included]
        gsmet.append(dict(Dataset=ds, Contrast=context, Method='GS-DFA', Quantity='native_FC_orientation_aligned',
                          Panel='own_available_FC_panel_not_shared_with_DPFA', N_total=len(t), N_excluded=len(t)-len(z),
                          **metrics(z.MFA_value, z.Model_value)))
    save(pd.DataFrame(gsmet), 'gsdfa_native_fc_metrics.csv')
    return delta, oldmetrics


def figures(stats,oldmetrics):
    from plot import plot_dpfa
    return plot_dpfa(stats,oldmetrics,DEST)


def report(table, stats):
    summaries = stats.groupby(['Dataset','Quantity']).agg(N_contrasts=('Contrast','nunique'), N_min=('N','min'), N_max=('N','max'),
                    Median_MAE=('MAE','median'), Median_NAE=('NAE','median'), Median_Spearman=('Spearman_rho','median'),
                    Median_direction_agreement=('Direction_agreement','median')).reset_index()
    save(summaries,'DPFA_NATIVE_DATASET_SUMMARY.csv')
    lines = ['# Benchmark 1 · Reaction change audit', '',
             '## Implementation', '',
             '| Method | Quantity | Native or derived | Experimental reference | Status |',
             '|---|---|---|---|---|']
    for r in table.itertuples():
        lines.append(f'| {r.Method} | {r.Actual_Axis1B_quantity} | {r.Native_or_derived} | {r.Experimental_reference} | {r.Implementation_status} |')
    lines += ['', '## Scope', '',
              'State fluxes are evaluated separately. The audit reproduces the 12 original C_adj comparisons and checks C_r on the same 79 Gerosa and 51 Ishii pairs.',
              'The main figure reports MAE and NAE for native C_r and C_adj. Auxiliary Δv maps evaluate input fluxes from tINIT+pFBA. Colour saturates at NAE = 2 while labels retain the original values.', '',
              '## DPFA scores', '',
              'Model C_r, C_adj and C_tilde come directly from the production DRF files. The audit checks saved values without recomputing the network background.',
              'MFA uses C_r = (v_condition − v_control) / (|v_condition| + |v_control|), C_mu = (mu_condition − mu_control) / (mu_condition + mu_control) and C_adj = (C_r − C_mu) / (1 − C_r × C_mu).',
              'The audit checks 295 flux pairs against the source tables, dividing Ishii values by 100. Growth comes from Gerosa 13cmfa.csv or Ishii dilution rates of 0.2 (RF and KO) and 0.7 h⁻¹ (WT_0_7).',
              'All 130 retained pairs have positive mapped and experimental fluxes. Magnitude and signed formulas agree here. On, Off, Reversed and Inactive have no continuous score. Composite mappings require one nonzero reaction or a verified chain anchor.', '',
              'MAE = mean |model − MFA|. NAE = sum |model − MFA| / sum |MFA|, computed separately for each score. A zero denominator gives NA. Direction agreement uses a tolerance of 1e-6.',
              'Lower NAE is better. NAE = 1 for a zero prediction with a nonzero denominator. Zero means no change for C_r or Δv and background-following change for C_adj. The denominators differ across scores.', '',
              '## Native DPFA results', '',
              summaries.to_markdown(index=False, floatfmt='.4f'), '',
              'Medians summarise contrasts. The full table reports sample sizes, exclusions, sign agreement, errors, Spearman correlation and regression statistics per contrast.',
              'For Ishii pgm, MAE ≈ 0.190 and NAE ≈ 7.843 reflect a small denominator of about 0.242 across ten observations.', '',
              '## Centre adjustment and ranks', '',
              'For |m| < 1, the derivative (1 − m²)/(1 − Cm)² is positive. Spearman correlations agree in 10 of 12 contrasts. Floating-point ties explain the small differences for Galactose and Succinate. See centering_rank_diagnostics.csv.',
              'Effects vary by contrast. For example, WT_0_7 MAE increases after adjustment.', '',
              '## Other methods', '',
              '- E-Flux2, SPOT and METAFlux reconstruct states. Δv and DPFA-transformed C_adj are derived metrics. Model constraints differ despite uptake normalisation.',
              '- ΔFBA provides native Δv in mmol/gDW/h. Both original panels use corrected growth. Missing model state fluxes prevent reconstruction of the Canberra denominator and background. Solver limitations remain. Benchmark 2 retains its original version.',
              '- GS-DFA uses saved FC = (mean_control − mean_condition) / abs(mean_control + mean_condition). Positive values indicate a decrease. Reversals can exceed ±1. The audit aligns orientation and compares all finite tested scores with equivalent MFA FC. Native calls and adjusted p-values remain unchanged.',
              '- Sample-mean Δv is a separate estimate. Native FC used a rounded random subsample. Experimental distributions and independent replicates are unavailable for KS/FDR calibration.', '',
              '## Limitations', '',
              'Growth approximates the network background. Missing observations and undefined scores remain missing. This analysis does not propagate MFA or growth uncertainty or establish significance or general superiority.', '',
              '## Reproduction', '',
              '```bash',
              'python scripts_benchmarking/benchmark_test_1_changes/audit.py',
              '```', '',
              'See inputs.json for checksums and validation/protected_before.json and verification.json for integrity checks. Use --output with an empty directory to compare CSV and figure files.']
    (DEST / 'report.md').write_text('\n'.join(lines)+'\n')
    (DEST / 'README.md').write_text('''# Benchmark Test 1 — reaction changes native audit v2

Start with report.md and BENCHMARK_TEST_1_CHANGES_METHOD_AUDIT.csv. The primary DPFA validation uses saved production C_r and C_adj on the same 130 included indicator–contrast pairs. Existing C_adj metrics are verified unchanged. INPUT_DELTA_HEATMAP_DATA.csv and *_input_delta_NAE figures are supplementary input reconstruction diagnostics, not native DPFA validation. DeltaFBA and GS-DFA use separate native scales and panels; no six-method common-score leaderboard is created.

Reproduce from repository root with `/opt/miniforge/bin/python scripts_benchmarking/benchmark_test_1_changes/audit.py`. This writes only this new audit directory. Use `--output /tmp/axis1b_native_repeat` for an independent rendering. Requirements: numpy, pandas, scipy, matplotlib, tabulate. No DPFA imports, model optimisation, sampling, enrichment or statistical hypothesis tests run. Existing workflow/predictions/benchmarks/manuscripts stay unchanged. All three new figures are PNG (350 dpi), SVG and PDF.
''')


