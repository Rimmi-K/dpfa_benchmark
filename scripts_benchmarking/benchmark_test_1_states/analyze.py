"""Approved single-state flux accuracy; tINIT+pFBA only, saved predictions."""
from pathlib import Path
import argparse,json,hashlib
import numpy as np,pandas as pd
from scipy.stats import spearmanr
ROOT=next(p for p in Path(__file__).resolve().parents if (p/'DPFA').is_dir() and (p/'scripts_benchmarking').is_dir())
P=ROOT/'inputs/b1'
GS='tINIT sampling-derived estimate (auxiliary; not native GS-DFA)'

def load(name):
 d=pd.read_csv(P/name);return d.replace({'Method':{'DPFA':'tINIT+pFBA','GS-DFA sampling-derived flux estimate':GS}})

def metrics(x,y):
 x=np.asarray(x,float);y=np.asarray(y,float);n=len(x);den=np.abs(x).sum();d=dict(N=n,NAE=np.abs(y-x).sum()/den if den>0 else np.nan,MAE=np.abs(y-x).mean() if n else np.nan,Sum_abs_MFA=den,slope=np.nan,intercept=np.nan,Pearson_r=np.nan,Spearman_rho=np.nan,R2=np.nan,regression_status='insufficient_N_or_constant_x')
 if n>=2 and np.ptp(x)>0:
  co=np.linalg.lstsq(np.column_stack([np.ones(n),x]),y,rcond=None)[0];d.update(intercept=co[0],slope=co[1],regression_status='constant_y_correlations_R2_undefined' if np.ptp(y)==0 else 'defined')
  if np.ptp(y)>0:d.update(Pearson_r=np.corrcoef(x,y)[0,1],Spearman_rho=spearmanr(x,y).statistic,R2=1-np.square(y-co[0]-co[1]*x).sum()/np.square(y-y.mean()).sum())
 return d

def main(output):
 output.mkdir(parents=True,exist_ok=True)
 A=load('state_estimates.csv').rename(columns={'State':'Context'})
 A=A[A.Method.eq('tINIT+pFBA')].copy();A['Scenario']='unchanged';A['Axis']='1A'
 # Preserve inherited mapping/status; do not retain exclusions imposed by retired methods.
 approved=pd.read_csv(ROOT/'inputs/b1/state_reaction_level.csv',float_precision='round_trip')
 approved=approved[approved.Method.eq('tINIT+pFBA')].set_index(['Dataset','Context','Indicator'])
 A['legacy_common_panel']=[bool(approved.loc[(r.Dataset,r.Context,r.Indicator),'primary_common_panel']) for r in A.itertuples()]
 A['primary_common_panel']=A.status.eq('included');A['locked_before_after_panel']=A.primary_common_panel
 A['absolute_error']=(A.Predicted-A.MFA).abs()
 rows=[];coverage=[]
 for (ds,context),g in A.groupby(['Dataset','Context'],sort=False):
  available=set(g.loc[g.status.eq('included'),'Indicator'])
  for panel,mask in [('common',g.primary_common_panel),('method_maximal',g.status.eq('included')),('legacy_common',g.legacy_common_panel & g.status.eq('included'))]:
   z=g[mask];rows.append(dict(Axis='1A',Dataset=ds,Context=context,Scenario='unchanged',Method='tINIT+pFBA',Panel=panel,Role='primary' if panel!='legacy_common' else 'historical_panel',**metrics(z.MFA,z.Predicted)))
  coverage.append(dict(Axis='1A',Dataset=ds,Context=context,Method='tINIT+pFBA',N_experimental=int(g.MFA.notna().sum()),N_available=len(available),N_common=len(available),N_legacy_common=int((g.legacy_common_panel & g.status.eq('included')).sum())))
 M=pd.DataFrame(rows)
 A.to_csv(output/'state_flux_reaction_level.csv',index=False,float_format='%.17g',na_rep='NA')
 M.to_csv(output/'state_flux_metrics.csv',index=False,float_format='%.17g',na_rep='NA')
 pd.DataFrame(coverage).to_csv(output/'method_coverage.csv',index=False)
 M[M.Panel.eq('common')].groupby(['Dataset','Method']).agg(N_contexts=('Context','size'),median_NAE=('NAE','median'),median_MAE=('MAE','median'),median_Spearman=('Spearman_rho','median')).reset_index().to_csv(output/'descriptive_summary.csv',index=False)
 (output/'source_manifest.json').write_text(json.dumps({str(q.relative_to(ROOT)):hashlib.sha256(q.read_bytes()).hexdigest() for q in [P/'state_estimates.csv',ROOT/'inputs/b1/state_reaction_level.csv']},indent=2)+'\n')
 (output/'report.md').write_text('# Benchmark Test 1 — state fluxes: предсказанные потоки против 13C-MFA\n\nТолько tINIT+pFBA. Исходные состояния, единицы, маппинг, исключения и функция metrics сохранены. Основная панель — доступные tINIT+pFBA индикаторы (прежняя method_maximal); legacy_common сохраняет прежнее пересечение с исключёнными методами только для сверки. Все прежние метрики tINIT+pFBA воспроизводятся на тех же панелях. Нет парных delta-v, сравнительных Cr/FC, новых оптимизаций или тестов превосходства.\n')
 from plot import main as render
 render(output)

 # Reproducible supplementary export; existing scientific values are unchanged.
 import subprocess,os
 subprocess.run([os.environ.get('DPFA_XLSX_PYTHON','/opt/miniforge/bin/python'),str(Path(__file__).resolve().parent.parent/'final_comparison/supplementary.py'),'benchmark_test_1_states','--output',str(output)],check=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',type=Path,default=ROOT/'results_benchmarking/b1/states');main(p.parse_args().output)
