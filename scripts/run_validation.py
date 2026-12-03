"""One-command validation in the active Python environment; does not install anything.
All results, including failures and skips, are retained in a new ZIP.
"""
import argparse,hashlib,json,os,platform,subprocess,sys,time,zipfile,datetime,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from aptcas.provenance import environment
from aptcas.engines import capabilities

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=ROOT/'Windows_Validation_Results.zip');p.add_argument('--local-only',action='store_true',help='Run portable checks without actual external-engine tests; not final Windows acceptance.');a=p.parse_args()
    stamp=datetime.datetime.now().strftime('%Y%m%d_%H%M%S_%f');work=ROOT/('validation_'+stamp);work.mkdir();rows=[];env=environment();env['engine_capabilities']=capabilities();env['timestamp_utc']=datetime.datetime.now(datetime.timezone.utc).isoformat();(work/'environment.json').write_text(json.dumps(env,indent=2),encoding='utf-8')
    # Relevant dependency versions only: avoid dumping personal file paths/private package indexes.
    def run(name,args,timeout=900):
        log=work/(name+'.log');t=time.perf_counter();print('Running:',name,flush=True)
        try:
            with log.open('w',encoding='utf-8') as f:result=subprocess.run([sys.executable,*map(str,args)],cwd=ROOT,stdout=f,stderr=subprocess.STDOUT,timeout=timeout,env={**os.environ,'PYTHONUTF8':'1'});code=result.returncode
        except Exception:
            with log.open('a',encoding='utf-8') as f:f.write(traceback.format_exc());code=99
        rows.append(dict(name=name,exit_code=code,seconds=time.perf_counter()-t,status='PASS' if code==0 else 'FAIL_OR_SKIP',log=log.name));print(name,rows[-1]['status'],code,flush=True);return code
    run('pytest',['-m','pytest','-q','-rs'])
    run('public_models',['scripts/validate_public_models.py','--out',work/'public_models.json','--archive-dir',work])
    if not a.local_only:
        run('vienna_smoke',['backend_selftest.py','--engine','vienna','--out',work/'vienna_smoke.json'])
        run('vienna_direct',['scripts/validate_vienna_direct.py','--out',work/'vienna_direct.json'])
        run('atp_vienna_quick',['unified_cli.py','--config','examples/ATP_27_vienna_quick.json','--mode','offset','--strict-engine','--out',work/'ATP_Vienna_MODEL.zip'])
    else: rows.append(dict(name='external_engine_suite',status='SKIPPED_LOCAL_ONLY',exit_code=None))
    # The CLI strict flag covers explicit backend errors; additionally verify actual complete engine calculations.
    if not a.local_only and (work/'ATP_Vienna_MODEL.zip').exists():
        try:
            with zipfile.ZipFile(work/'ATP_Vienna_MODEL.zip') as z:
                prov=json.loads(z.read('Run_provenance.json'));manifest=json.loads(z.read('manifest.json'));assert all(hashlib.sha256(z.read(k)).hexdigest()==v for k,v in manifest['sha256'].items());assert prov['requested_backend']=='vienna' and prov['external_engine_completed']==prov['candidate_count']==18 and prov['external_engine_failed']==0 and prov['model_computable']==18
            rows.append(dict(name='atp_vienna_complete',exit_code=0,status='PASS'))
        except Exception:rows.append(dict(name='atp_vienna_complete',exit_code=1,status='FAIL',error=traceback.format_exc()))
    ok=all(r['status']=='PASS' for r in rows)
    summary=dict(version=env['version'],scope='Computational verification only; GUI manual acceptance and experimental validation are separate.',overall='PASS' if ok else 'LOCAL_ONLY' if a.local_only and all(r['exit_code']==0 for r in rows if r['exit_code'] is not None) else 'NOT_FULLY_PASSED',checks=rows,gui_manual='Not run by this script',platform=platform.system())
    (work/'summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    manifest={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in work.iterdir() if f.is_file()};(work/'sha256.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8');a.out.parent.mkdir(parents=True,exist_ok=True);tmp=a.out.with_suffix('.tmp')
    with zipfile.ZipFile(tmp,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for f in sorted(work.iterdir()):
            if f.is_file():z.write(f,f.name)
    tmp.replace(a.out);print('Result:',a.out,'Status:',summary['overall']);return 0 if ok or summary['overall']=='LOCAL_ONLY' else 1
if __name__=='__main__':sys.exit(main())
