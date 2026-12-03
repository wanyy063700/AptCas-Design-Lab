"""Measure a first batch at fixed configuration; no GUI/ZIP export or experimental data."""
import argparse, json, os, platform, statistics, subprocess, sys, time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from aptcas.studio import BatchPlan
from aptcas.provenance import environment

def one(n):
    c=json.loads((ROOT/'examples/synthetic_scaling.json').read_text())
    c['offset'].update(total_length=40,core_min=8,core_max=24,direction='all_splits')
    t=time.perf_counter();p=BatchPlan(c,'offset',batch_size=n);r=p.next();elapsed=time.perf_counter()-t
    assert len(r['candidates'])==n
    try:
        import resource
        rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/(1024**2 if sys.platform=='darwin' else 1024)
    except ImportError:rss=None
    return dict(n=n,seconds=elapsed,peak_process_RSS_MiB=rss,geometry_total=p.total,has_more=p.has_more,model_computable=r['provenance']['model_computable'],config_sha256=r['provenance']['config_sha256'])

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=ROOT/'qa/scaling.json');p.add_argument('--one',type=int);p.add_argument('--repeats',type=int,default=3);p.add_argument('--sizes',type=int,nargs='+',default=[100,500,1000,5000]);a=p.parse_args()
    if a.one:print(json.dumps(one(a.one)));return
    rows=[]
    for n in a.sizes:
        reps=[json.loads(subprocess.check_output([sys.executable,__file__,'--one',str(n)],text=True)) for _ in range(a.repeats)]
        rows.append(dict(n=n,median_seconds=statistics.median(x['seconds'] for x in reps),min_seconds=min(x['seconds'] for x in reps),max_seconds=max(x['seconds'] for x in reps),median_peak_RSS_MiB=statistics.median(x['peak_process_RSS_MiB'] for x in reps) if reps[0]['peak_process_RSS_MiB'] is not None else None,repetitions=reps))
        print(json.dumps(rows[-1]),flush=True)
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(dict(environment=environment(),processor=platform.processor(),logical_cpus=os.cpu_count(),scope='First batch, 42-nt seeded synthetic input, 40-nt blocker, 8–24 bp core, all splits; local NN with tails ignored; includes candidate generation, model calculations, sorting, and provenance; excludes Python imports, GUI, export. Peak whole-process RSS includes imports; independent fresh subprocesses. Not a full-engine benchmark.',rows=rows),indent=2))
if __name__=='__main__':main()
