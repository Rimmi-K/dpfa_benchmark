"""Approved native Benchmark Test 1 changes; DPFA Cr/Cr_adj, DeltaFBA and GS-DFA only."""
from pathlib import Path
import argparse
import hashlib
import importlib.util
import json
import os
import shutil
os.environ.setdefault('MPLCONFIGDIR', '/tmp/dpfa_axis1b_extended_mpl')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
matplotlib.rcParams['svg.hashsalt'] = 'dpfa-axis1b-native-v3'
ROOT=next(p for p in Path(__file__).resolve().parents if (p/'DPFA').is_dir() and (p/'scripts_benchmarking').is_dir())
BASE = ROOT/'results_benchmarking'
DEFAULT = BASE / 'b1/changes'
spec = importlib.util.spec_from_file_location('verified_audit', Path(__file__).with_name('audit.py'))
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


def write(df, path):
    df.to_csv(path, index=False, na_rep='NA', float_format='%.17g', lineterminator='\n')


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, default=DEFAULT)
    out=parser.parse_args().output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    protected = [ROOT/'scripts_benchmarking/Snakefile', ROOT/'DPFA/utils/flux_utils.py']
    protected.extend((ROOT/'inputs/b1').glob('*.csv'))
    protected.extend((ROOT/'inputs/h1').glob('*.csv'))
    before={str(p.relative_to(ROOT)):audit.sha(p) for p in protected}
    checked=out/'verification_sources'
    checked.mkdir(exist_ok=True)
    audit.DEST=checked
    data, dpmet=audit.dpfa()
    flux, oldmet=audit.comparators(data)
    # Audit functions assert all 590 MFA state values, production scores/backgrounds,
    # native FC orientation and inherited mapping panels against their saved sources.
    dp=data.rename(columns={'Indicator':'Reaction','C_r_model_production':'Cr_model',
                            'C_r_MFA_signed':'Cr_MFA','C_adj_model_production':'Cr_adj_model',
                            'C_adj_MFA':'Cr_adj_MFA','comparison_status':'Comparison_status'}).copy()
    dp['Comparison_status']=np.where(dp.included_test2,'included',dp.Comparison_status)
    for prefix in ['Cr','Cr_adj']:
        dp[prefix+'_absolute_error']=np.where(dp.included_test2,abs(dp[prefix+'_model']-dp[prefix+'_MFA']),np.nan)
    columns=['Dataset','Contrast','Reaction','Cr_model','Cr_MFA','Cr_adj_model','Cr_adj_MFA',
             'Cr_absolute_error','Cr_adj_absolute_error','Comparison_status','Mapping','Model_reaction_ID',
             'MFA_control','MFA_condition','C_mu','C_tilde_production','included_test2']
    write(dp[columns],out/'dpfa_reactions.csv')
    gs=pd.read_csv(checked/'gsdfa_native_fc_reaction_level.csv',float_precision='round_trip')
    gs=gs.rename(columns={'Indicator':'Reaction','FC_saved':'GS_DFA_FC_raw',
                         'Model_value':'GS_DFA_FC_aligned','MFA_value':'MFA_FC'})
    gs['Comparison_status']=np.where(gs.Included,'included',gs.Exclusion_reason)
    gs['Absolute_error']=np.where(gs.Included,abs(gs.GS_DFA_FC_aligned-gs.MFA_FC),np.nan)
    write(gs[['Dataset','Contrast','Reaction','GS_DFA_FC_raw','Orientation_multiplier',
              'GS_DFA_FC_aligned','MFA_FC','Absolute_error','Comparison_status','Mapping',
              'Native_tested','Native_call','Native_adjusted_p','MFA_control','MFA_condition','Source']],
          out/'gsdfa_native_fc.csv')
    rows=[]
    def add(ds,contrast,method,name,kind,z,x,y,panel,units):
        met=audit.metrics(z[x],z[y])
        rows.append(dict(Dataset=ds,Contrast=contrast,Method=method,Metric_name=name,
                         Metric_type=kind,**met,Evaluation_status='Evaluated',Panel=panel,
                         Native_metric_available=kind=='native',Scale=units))
    for (ds,ct),t in dp.groupby(['Dataset','Contrast'],sort=False):
        z=t[t.included_test2]
        for name in ['Cr','Cr_adj']:
            add(ds,ct,'DPFA',name,'native',z,name+'_MFA',name+'_model','paired_native_Cr_Cadj','dimensionless '+name)
    for (ds,ct),t in gs.groupby(['Dataset','Contrast'],sort=False):
        add(ds,ct,'GS-DFA','FC_orientation_aligned','native',t[t.Included],'MFA_FC','GS_DFA_FC_aligned',
            'method_maximal_native_FC','dimensionless (control-condition)/abs(control+condition)')
    diagnostic=flux[flux.Scenario.eq('corrected')].copy()
    for (ds,ct,method),t in diagnostic.groupby(['Dataset','Context','Method'],sort=False):
        if method != 'DeltaFBA':
            continue
        z=t[t.status.eq('included')]
        name='delta_v' if method=='DeltaFBA' else 'delta_v_from_scaled_state_fluxes'
        add(ds,ct,method,name,'native' if method=='DeltaFBA' else 'benchmark-derived',z,'MFA','Predicted',
            'method_maximal_corrected_approved_Axis1','mmol/gDW/h')
        old=oldmet[oldmet.Dataset.eq(ds)&oldmet.Context.eq(ct)&oldmet.Method.eq(method)&
                   oldmet.Scenario.eq('corrected')&oldmet.Panel.eq('method_maximal')].iloc[0]
        for key in ['N','MAE','NAE','Spearman_rho']:
            assert np.isclose(rows[-1][key],old[key],equal_nan=True,atol=1e-12)
        if method!='DeltaFBA':
            rows.append(dict(Dataset=ds,Contrast=ct,Method=method,Metric_name='no_native_between_condition_metric',
                             Metric_type='native',N=np.nan,MAE=np.nan,NAE=np.nan,Spearman_rho=np.nan,
                             Direction_agreement=np.nan,Evaluation_status='Not applicable: native output is a single-state flux vector',
                             Panel='not applicable',Native_metric_available=False,Scale='not applicable'))
    met=pd.DataFrame(rows)
    required=['Dataset','Contrast','Method','Metric_name','Metric_type','N','MAE','NAE','Spearman_rho','Direction_agreement','Evaluation_status']
    met=met[required+[c for c in met if c not in required]]
    assert len(met)==48 and not met.duplicated(['Dataset','Contrast','Method','Metric_name']).any()
    write(met,out/'metrics_by_contrast.csv')
    write(diagnostic,out/'auxiliary_input_delta_reaction_level.csv')
    evaluated=met[met.Evaluation_status.eq('Evaluated')]
    summary=evaluated.groupby(['Dataset','Method','Metric_name','Metric_type'],sort=False).agg(
        Evaluable_contrasts=('N','size'),N_min=('N','min'),N_max=('N','max'),
        N_total=('N','sum'),Median_MAE=('MAE','median'),Median_NAE=('NAE','median'),
        Median_Spearman=('Spearman_rho','median'),Median_direction_agreement=('Direction_agreement','median')).reset_index()
    write(summary,out/'native_and_derived_dataset_summary.csv')
    definitions=[
      ['DPFA','Yes','Cr=(abs(vB)-abs(vA))/(abs(vB)+abs(vA)); Cr_adj=(Cr-C_tilde)/(1-Cr*C_tilde)',
       'Production values read unchanged; growth-centred experimental analogue; positive continuous paired panel only',
       'DPFA/utils/flux_utils.py::_signed_canberra, classify_canberra_magnitude',
       'Current adaptive formulation: local manuscript Methods/DRF; earlier application DOI 10.1038/s41598-026-73987-6 is not a verified source of the present adaptive formula',
       'dpfa_manuscript_axis2_strict19_selection_2026-11-30.tex; saved production drf CSVs'],
      ['E-Flux2','No','Single-state max biomass, then min ||v||_2^2 at optimal biomass',
       'delta_v and DPFA transforms are benchmark-derived',
       'methods/eFlux/eflux2.m; methods/eFlux/python/efluxpy.py::eflux2',
       '10.1371/journal.pone.0157101; Materials and Methods / Two different optimization strategies / E-Flux2, Eqs 5-6',
       'https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0157101'],
      ['SPOT','No','Single-state maximize uncentred correlation of flux and mapped expression, equivalent SOCP',
       'delta_v and DPFA transforms are benchmark-derived',
       'methods/eFlux/spot.m; methods/eFlux/python/efluxpy.py::spot',
       '10.1371/journal.pone.0157101; same Methods section / SPOT, Eqs 7-8',
       'https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0157101'],
      ['METAFlux','No','Single-state quadratic objective 0.5*v^T*v-a*C^T*v under MRAS and medium constraints',
       'Evaluated bulk flux solver outputs state vectors; downstream cohort tests are not a native paired reaction effect size',
       'methods/METAFlux/R/optimization.R::compute_flux; methods/METAFlux/python/metaflux.py',
       '10.1038/s41467-023-40457-w; Methods / Optimization framework / Solving FBA using quadratic programming, Eqs 7-9',
       'https://pmc.ncbi.nlm.nih.gov/articles/PMC10423258/'],
      ['DeltaFBA','Yes','delta_v=v_perturbed-v_control; S*delta_v=0; consistency optimization followed by L2 minimization',
       'Compare with MFA physical delta_v; absolute state fluxes and Canberra denominators are not identifiable from delta alone',
       'methods/DeltaFBA/; approved corrected Axis1 flux/axis1b_reaction_level.csv',
       '10.1371/journal.pcbi.1009589; Materials and methods / Method formulation, Eqs 1-15',
       'https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1009589'],
      ['GS-DFA','Yes','FC_saved=(mean_control-mean_condition)/abs(mean_control+mean_condition)',
       'Saved rounded/subsampled FC; align signed mapping orientation; KS/FDR are not flux-change magnitudes',
       'scripts_benchmarking/axis2_gsdfa.py::test_columns; methods/GS-DFA/Analysis/KS_Test/KS_Test.ipynb',
       '10.1371/journal.pcbi.1008860; Methods / Differential flux analysis / Determining differentially altered flux; protocol 10.1016/j.xpro.2024.103291 step 11b',
       'https://pmc.ncbi.nlm.nih.gov/articles/PMC11404131/']]
    defs=pd.DataFrame(definitions,columns=['Method','Native_reaction_change_available','Definition','Comparison_and_limitations','Implementation','Original_publication_locator','Source'])
    defs=defs[defs.Method.isin(['DPFA','DeltaFBA','GS-DFA'])].copy()
    write(defs,out/'method_native_definitions.csv')
    from plot import main as render_figures
    render_figures(out)
    assert len(dp)==295 and len(gs)==295
    assert not dp.duplicated(['Dataset','Contrast','Reaction']).any()
    assert not gs.duplicated(['Dataset','Contrast','Reaction']).any()
    assert int(dp.included_test2.sum())==130 and int(gs.Included.sum())==217
    assert (gs.GS_DFA_FC_raw*gs.Orientation_multiplier).equals(gs.GS_DFA_FC_aligned)
    assert all(audit.sha(ROOT/p)==digest for p,digest in before.items())
    inputs=dict(audit.manifest)
    for p in [Path(__file__).resolve(),Path(__file__).with_name('audit.py'),ROOT/'DPFA/utils/flux_utils.py']:
        inputs[str(p.relative_to(ROOT))]=audit.sha(p)
    (out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
    (out/'protected_files_sha256.json').write_text(json.dumps(before,indent=2)+'\n')
    (out/'verification.json').write_text(json.dumps(dict(candidate_pairs=295,DPFA_included=130,GS_DFA_included=217,
        GS_DFA_negative_orientation=int((gs.Orientation_multiplier==-1).sum()),metric_rows=len(met),
        protected_existing_files=len(before),protected_files_unchanged=True,
        no_optimization_sampling_enrichment=True,missing_substituted_with_zero=False),indent=2)+'\n')
    (out/'report.md').write_text(report(defs,summary,met),encoding='utf-8')
    (out/'README.md').write_text('# Benchmark Test 1 — reaction changes: native comparison metrics\n\nSee report.md. Reproduce: python scripts_benchmarking/benchmark_test_1_changes/analyze.py. No solver/sampling; original signed coordinates and panels preserved. scCellFie/dFVA are not assigned an artificial MFA metric.\n')

    import subprocess,os
    subprocess.run([os.environ.get('DPFA_XLSX_PYTHON','/opt/miniforge/bin/python'),str(Path(__file__).resolve().parent.parent/'final_comparison/supplementary.py'),'benchmark_test_1_changes','--output',str(out)],check=True)
    print(summary.to_string(index=False))
    print(json.dumps(json.loads((out/'verification.json').read_text())))


def report(defs,summary,met):
    return '\n'.join(['# Benchmark Test 1 — reaction changes: исходный протокол сравнительных метрик','',
        'DPFA: сохранённые signed Cr и Cr_adj; экспериментальные аналоги рассчитаны исходными формулами. Model Cr_adj использует сохранённый production-фон, MFA Cr_adj — утверждённый ростовой фон. Фон не переоценивается по ограниченной MFA-панели; её медиана не принудительно обнуляется.',
        'DeltaFBA: signed delta-v модели против signed delta-v MFA, утверждённый corrected Axis1 вариант. GS-DFA: сохранённый signed FC против такого же FC от MFA, исходная ориентация сохранена.',
        'Нет модулей, нового общего ориентира или пересечения панелей. Исходные метрики audit.metrics, исключения и method-specific панели неизменны. 48 строк = 12 контрастов x (Cr, Cr_adj, delta-v, FC).',
        'tINIT+pFBA относится к Benchmark Test 1 — state fluxes. scCellFie и paired dFVA не включены в основной Benchmark Test 1 — reaction changes: эквивалентный экспериментальный RAL и gap из точечных MFA не определены. Ранее рассчитанные интервалы dFVA сохранены только как supplement.',
        'reproducibility_comparison.csv содержит сверку с архивным утверждённым Benchmark Test 1 — reaction changes по всем метрикам. Исходные алгоритмы, параметры и предсказания не изменены.'])+'\n'


if __name__=='__main__':main()
