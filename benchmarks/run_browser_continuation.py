"""Complete large design-only browser batch task; no biological labels or thermodynamic claims."""
import argparse,sys,hashlib,json,time,math,zipfile,io
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from nar_browser import example
from browser_studio import StudioSession
from aptcas.provenance import environment

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=ROOT/'qa'/'rc5'/'browser_continuation.json');a=p.parse_args()
    c=example('ATP variants');c.update(title='Artificial software fixture',aptamer='ACGT'*10,target_name='Hypothetical fixture; no binding claim',target_kd=None,target_kd_note='',model_enabled=False,length_min=30,length_max=30,sub_positions='',max_substitutions=2,ins_enabled=True,ins_lengths=[1,2,3],del_enabled=False,loop_enabled=False,guide_enabled=False,max_generated=5)
    q=dict(config=c,mode='variants',window=[1,30],batch_size=1000);s=StudioSession()
    try:
        expect=1+30*3+math.comb(30,2)*9+29*(4+16+64);preview=s.preview(q);assert int(preview['count'])==expect
        rows=[];hashes=set();start=time.perf_counter();d=s.start(q)
        while True:
            b=d['batch'];data,_=s.archive({'batch':b['id']})
            with zipfile.ZipFile(io.BytesIO(data)) as z:
                m=json.loads(z.read('manifest.json'));assert all(hashlib.sha256(z.read(k)).hexdigest()==v for k,v in m['sha256'].items());r=json.loads(z.read('results_MODEL.json'))
            keys={x['design_sha256'] for x in r['candidates']};assert len(keys)==b['count'] and not keys&hashes;hashes.update(keys);assert all(x['KdB_nM'] is None for x in r['candidates']);rows.append({'batch':b['id'],'records':b['count'],'processed':b['processed'],'archive_bytes':len(data)});print(rows[-1],flush=True)
            if not d['state']['can_continue']:break
            d=s.next()
        assert len(hashes)==expect==sum(r['records'] for r in rows)
        out=dict(environment=environment(),scope='Browser adapter, full sequence design and per-batch report export; artificial fixture, backend none, no thermodynamics.',preview=preview,expected=expect,completed=len(hashes),duplicate_design_fingerprints=0,batches=rows,elapsed_seconds=time.perf_counter()-start,archive_bytes=s.bytes,status='PASS')
        a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2),encoding='utf-8');print(json.dumps(out,indent=2))
    finally:s.close()
if __name__=='__main__':main()
