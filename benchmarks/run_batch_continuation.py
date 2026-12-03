"""Full 11,883-record continuation; separate lightweight 50k geometry enumeration.
Measures compact batch CSV writes and one full ZIP, not GUI history or actual engines.
"""
import csv,hashlib,io,itertools,json,math,sys,time,zipfile
try: import resource
except ImportError: resource=None
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from aptcas.studio import BatchPlan
from aptcas.unified import validate
from aptcas.offset import geometry,count_offset
from aptcas.unified_export import bundle
from aptcas.provenance import environment
qa=ROOT/'qa/rc3';c=json.loads((ROOT/'examples/synthetic_scaling.json').read_text());c['offset'].update(total_length=40,core_min=8,core_max=24,direction='all_splits');c['export_top']=1
p=BatchPlan(c,'offset',batch_size=1000);seen=set();batches=[];total=0;model_count=0;export_seconds=0;fields=['candidate','design_sha256','blocker','KdB_nM','blank_pct','focus_total_pct','focus_net_pp','overall_status'];t0=time.perf_counter()
with (qa/'continuation_MODEL.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader()
 while p.has_more:
  t=time.perf_counter();r=p.next();calc=time.perf_counter()-t;rows=r['candidates'];keys={v['design_sha256'] for v in rows};assert len(keys)==len(rows) and not keys&seen;seen.update(keys);total+=len(rows);model_count+=r['provenance']['model_computable'];t=time.perf_counter();w.writerows(rows);f.flush();csv_s=time.perf_counter()-t;batches.append(dict(batch=p.number,n=len(rows),processed=total,compute_seconds=calc,csv_seconds=csv_s));print(batches[-1],flush=True)
  if p.number==1:
   t=time.perf_counter();d=bundle(r,export_top=1);(qa/'continuation_batch1_MODEL.zip').write_bytes(d);export_seconds=time.perf_counter()-t
   with zipfile.ZipFile(io.BytesIO(d)) as z:
    m=json.loads(z.read('manifest.json'));assert all(hashlib.sha256(z.read(k)).hexdigest()==v for k,v in m['sha256'].items())
  del r,rows
elapsed=time.perf_counter()-t0;assert total==p.total==11883
# Count geometry without full record construction or calculations.
c2=validate({**c,'offset':{**c['offset'],'total_length':100,'core_min':4,'core_max':42}});n=len(c2['aptamer']);o=c2['offset'];expected=sum((n-l+1)*(o['total_length']-l+1) for l in range(o['core_min'],o['core_max']+1));t=time.perf_counter();geos=list(itertools.islice(geometry(c2),50000));geom_s=time.perf_counter()-t;assert len(geos)==len(set(geos))==50000 and expected==count_offset(c2)
out=dict(environment=environment(),scope='Single Linux run; 1000 per batch; entire 11,883 geometry space; local NN including model and sequence guide; compact CSV all batches; full ZIP only batch 1; no GUI history, no restart, no external engines. 50k is geometry only.',total_records=total,unique_design_fingerprints=len(seen),model_computable=model_count,wall_seconds_including_CSV_first_ZIP=elapsed,screen_seconds_sum=sum(x['compute_seconds'] for x in batches),compact_csv_seconds_sum=sum(x['csv_seconds'] for x in batches),first_1000_full_zip_seconds=export_seconds,peak_process_RSS_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024 if resource else None,batches=batches,geometry_only=dict(total_space=expected,enumerated_unique=50000,seconds=geom_s,independent_count=expected,config=c2),config=c)
(qa/'continuation.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items() if k not in ('config','batches','environment','geometry_only')});print('geometry',expected,geom_s)
