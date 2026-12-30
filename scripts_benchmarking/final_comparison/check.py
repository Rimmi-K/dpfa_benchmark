"""Verify preserved scientific coordinates, panels and frozen reference results."""
from pathlib import Path
import hashlib,json
import numpy as np,pandas as pd
ROOT=next(p for p in Path(__file__).resolve().parents if (p/'DPFA').is_dir() and (p/'scripts_benchmarking').is_dir())
ARCH=ROOT/'inputs/b1/reference'
RETAINED=['DPFA','DeltaFBA + author enrichment','GS-DFA + author enrichment']
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return pd.read_csv(p,float_precision='round_trip')
def comparison(a,b,keys,cols,label):
 a=a.set_index(keys).sort_index();b=b.set_index(keys).sort_index()
 assert a.index.equals(b.index),label+' keys'
 checks=[]
 for col in cols:
  x=a[col].to_numpy(float);y=b[col].to_numpy(float)
  assert np.allclose(x,y,rtol=0,atol=1e-12,equal_nan=True),(label,col)
  d=np.abs(x-y);d=d[np.isfinite(d)]
  checks.append(dict(comparison=label,metric=col,n=len(x),max_abs_difference=float(d.max()) if len(d) else 0.,missing_identical=bool(np.array_equal(np.isnan(x),np.isnan(y)))))
 return checks

def main(axis,out=None):
 out=Path(out) if out else ROOT/'results_benchmarking/b1'/axis.split('_')[-1]
 checks=[];keys=['Dataset','Context','Panel']
 if axis=='benchmark_test_1_states':
  m=read(out/'state_flux_metrics.csv');a=read(out/'state_flux_reaction_level.csv')
  assert set(a.Method)=={'tINIT+pFBA'} and set(m.Method)=={'tINIT+pFBA'}
  old=read(ROOT/'inputs/b1/state_metrics.csv');old=old[old.Method.eq('tINIT+pFBA')]
  cols=['N','MAE','NAE','slope','intercept','Pearson_r','Spearman_rho','R2']
  checks+=comparison(old[old.Panel.eq('method_maximal')],m[m.Panel.eq('method_maximal')],keys,cols,'Benchmark Test 1 states original own panel')
  legacy=m[m.Panel.eq('legacy_common')].copy();legacy['Panel']='common'
  checks+=comparison(old[old.Panel.eq('common')],legacy,keys,cols,'Benchmark Test 1 states original common panel')
  own=m[m.Panel.eq('method_maximal')].copy();own['Panel']='common'
  checks+=comparison(own,m[m.Panel.eq('common')],keys,cols,'Benchmark Test 1 states one-method primary panel')
  original=read(ROOT/'inputs/b1/state_reaction_level.csv');original=original[original.Method.eq('tINIT+pFBA')]
  checks+=comparison(original,a,['Dataset','Context','Indicator'],['MFA','Predicted'],'Benchmark Test 1 states saved state fluxes')
 elif axis=='benchmark_test_1_changes':
  old=read(ARCH/'metrics_by_contrast.csv');old=old[old.Method.isin(['DPFA','DeltaFBA','GS-DFA'])]
  m=read(out/'metrics_by_contrast.csv');assert len(m)==48 and set(m.Method)=={'DPFA','DeltaFBA','GS-DFA'}
  assert set(m.Metric_name)=={'Cr','Cr_adj','delta_v','FC_orientation_aligned'}
  numeric=[c for c in m.select_dtypes(include='number').columns if c in old.columns]
  checks+=comparison(old,m,['Dataset','Contrast','Method','Metric_name'],numeric,'Benchmark Test 1 changes all original native metrics')
  for name,idcols,cols in [('dpfa_reactions.csv',['Dataset','Contrast','Reaction'],['Cr_model','Cr_MFA','Cr_adj_model','Cr_adj_MFA','MFA_control','MFA_condition']),('gsdfa_native_fc.csv',['Dataset','Contrast','Reaction'],['GS_DFA_FC_raw','GS_DFA_FC_aligned','MFA_FC'])]:
   checks+=comparison(read(ARCH/name),read(out/name),idcols,cols,'Benchmark Test 1 changes '+name)
  aux=read(out/'auxiliary_input_delta_reaction_level.csv');assert set(aux.Method)=={'DeltaFBA'}
  prot=json.loads((out/'protected_files_sha256.json').read_text())
  assert all(sha(ROOT/k)==v for k,v in prot.items())
 else:raise ValueError(axis)
 pd.DataFrame(checks).to_csv(out/'reproducibility_comparison.csv',index=False,float_format='%.17g')
 result=dict(status='PASS',axis=axis,approved_metrics_reproduced=True,checks=checks,max_abs_difference=max(c['max_abs_difference'] for c in checks),solver_runs=0,sampling_runs=0,no_protocol_selection_by_results=True)
 result['output_sha256']={str(p.relative_to(out)):sha(p) for p in out.rglob('*') if p.is_file() and p.name not in ['verification.json','layout_verification.json','plot_complete.json','report.md','README.md'] and not p.name.startswith('Table_')}
 (out/'verification.json').write_text(json.dumps(result,indent=2)+'\n')
 print(axis,'PASS; max numeric deviation',result['max_abs_difference'])
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('axis');p.add_argument('--output',type=Path);a=p.parse_args();main(a.axis,a.output)
