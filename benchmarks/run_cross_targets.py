"""Literature-input scenarios, not measured release; fixed independent settings."""
import csv,hashlib,json,sys,time,zipfile,io
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from aptcas.unified import defaults,screen
from aptcas.unified_export import bundle
from aptcas.provenance import environment
qa=ROOT/'qa/rc3/cases';qa.mkdir(parents=True,exist_ok=True)
configs={key:json.loads((ROOT/'examples'/(key+'_offset.json')).read_text()) for key in ('ATP_27','OTA_1_12_2','TBA1')}
rows=[]
for key,c in configs.items():
 (qa/(key+'_config.json')).write_text(json.dumps(c,indent=2));t=time.perf_counter();r=screen(c,'offset');elapsed=time.perf_counter()-t;v=r['candidates'];low=[x for x in v if x['blank_pct'] is not None and x['blank_pct']<=5];g=sum(bool(x['guides']) for x in v);both=sum(x['focus_total_pct'] is not None and x['focus_total_pct']>=90 for x in low);d=bundle(r,export_top=1);(qa/(key+'_MODEL.zip')).write_bytes(d)
 with zipfile.ZipFile(io.BytesIO(d)) as z:
  m=json.loads(z.read('manifest.json'));assert all(hashlib.sha256(z.read(k)).hexdigest()==h for k,h in m['sha256'].items())
 rows.append(dict(case=key,length_nt=len(c['aptamer']),target_Kd=c['target_kd'],unit=c['target_unit'],input_focus=c['focus_dose'],designs=len(v),unique_sequences=r['provenance']['unique_blocker_sequences'],computable=r['provenance']['model_computable'],blank_le_5=len(low),both_numeric_thresholds=both,guide_sequence_records=g,max_total_under_blank_5=max((x['focus_total_pct'] for x in low),default=None),screen_seconds=elapsed,config_sha256=r['provenance']['config_sha256'],archive_sha256=hashlib.sha256(d).hexdigest()))
 print(rows[-1],flush=True)
(qa/'summary.json').write_text(json.dumps(dict(environment=environment(),scope='Offset local reference scenarios, not experimental response. All target Kd values are literature transfers under hypothetical assay conditions; native/noncanonical folding is not modeled. Not fair inter-target performance comparison.',rows=rows),indent=2))
