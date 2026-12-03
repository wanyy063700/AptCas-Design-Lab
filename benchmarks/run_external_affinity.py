"""Fixed-model comparison against 21 published ITC facts; no fitting."""
import csv,json,math,sys
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from aptcas.small_molecule import core_nn
from aptcas.sequences import revcomp
from aptcas.provenance import environment
A='GATCGGGTGTGGGTGGCGTAAAGGGAGCATCGGACA'
cfg=dict(celsius=25.,na_mM=100.,k_mM=0.,mg_mM=10.,a_nM=100.,b_nM=100.)
rows=[]
with (ROOT/'benchmarks/data/ota_itc_table2.csv').open() as f:
 for q in csv.DictReader(f):
  s,e=int(q['start1']),int(q['end1']);a=A[s-1:e];b=revcomp(a);v=core_nn(a,b,cfg)
  rows.append(dict(start1=s,end1=e,core_A=a,blocker=b,length=len(a),hydrogen_bonds=2*len(a)+a.count('G')+a.count('C'),measured_kd_nM=float(q['kd_nM']),qualifier=q['qualifier'],reported_uncertainty_nM=float(q['reported_uncertainty_nM']) if q['reported_uncertainty_nM'] else None,predicted_kd_nM=v['local_Kd_ref_nM'],local_Tm_C=v['local_Tm_C'],local_DeltaG_ref_kcal_mol=v['local_DeltaG_ref_kcal_mol'],status=v['nn_status']))
valid=[r for r in rows if r['qualifier']=='=' and r['predicted_kd_nM'] is not None];y=np.log10([r['measured_kd_nM'] for r in valid]);x=np.log10([r['predicted_kd_nM'] for r in valid]);err=x-y
for r,d in zip(valid,err):r['log10_prediction_minus_measurement']=float(d)
def rho(v):return float(spearmanr(v,y).statistic)
out=dict(environment=environment(),source='10.3390/ijms23094876, Table 2; no calibration; numeric source facts transcribed',scope='Local perfect-duplex Mg=0 DeltaG/Kd reference vs full aptamer ITC with Mg/Ca and G-quadruplex. No direct ligand-release validation. Tm is not same salt model. Length and H bond scores are descriptive baselines, not fitted predictors.',config=cfg,n_total=len(rows),n_evaluable=len(valid),n_censored=1,metrics=dict(spearman_log_kd=rho(x),spearman_negative_length=rho([-r['length'] for r in valid]),spearman_negative_hydrogen_bonds=rho([-r['hydrogen_bonds'] for r in valid]),MAE_log10=float(np.mean(abs(err))),RMSE_log10=float(np.sqrt(np.mean(err**2))),mean_signed_log10_error=float(np.mean(err)),median_absolute_fold_error=float(np.median(10**abs(err))),within_10fold=int(np.sum(abs(err)<=1))),censored_result=rows[0],rows=rows)
qa=ROOT/'qa/rc3';qa.mkdir(exist_ok=True);(qa/'external_affinity.json').write_text(json.dumps(out,indent=2,allow_nan=False));
with (qa/'external_affinity_predictions.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0])+['log10_prediction_minus_measurement']);w.writeheader();w.writerows(rows)
print(json.dumps(out['metrics'],indent=2));print('Censored',rows[0]['predicted_kd_nM'])
