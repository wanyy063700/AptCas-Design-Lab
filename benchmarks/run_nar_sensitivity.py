"""Conditional sensitivity of the existing model; no fitting or experimental inference."""
import csv,json,sys,itertools
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from aptcas.unified import validate
from aptcas.small_molecule import feasibility
from aptcas.provenance import environment
base=json.loads((ROOT/'examples/ATP_27_offset.json').read_text());rows=[]
for kd,dose,blank,a in itertools.product([.6,3,6,12,60],[1,15,60,500],[1,5,10],[75,100,150,300]):
 c=validate({**base,'target_kd':kd,'focus_dose':dose,'max_blank_pct':blank,'a_nM':a})
 f=feasibility(c);rows.append(dict(target_kd_uM=kd,input_dose_uM=dose,a_nM=a,b_nM=c['b_nM'],**f))
out=ROOT/'qa/rc4';out.mkdir(parents=True,exist_ok=True)
with (out/'sensitivity_MODEL.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
s=dict(environment=environment(),n=len(rows),statuses={k:sum(r['status']==k for r in rows) for k in sorted(set(r['status'] for r in rows))},goal_possible=sum(r['goal_possible_in_model'] for r in rows),scope='Hypothetical parameter grid using existing finite-mass model, not experimental or sequence prediction.')
(out/'sensitivity_summary.json').write_text(json.dumps(s,indent=2));print(json.dumps(s,indent=2))
