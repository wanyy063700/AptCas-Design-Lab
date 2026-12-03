"""Independent arithmetic and design checks; no experimental or external-engine claims."""
import argparse,collections,csv,hashlib,json,math,sys,zipfile,itertools
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from aptcas.unified import validate,screen,enumerate_designs
from aptcas.provenance import environment
from aptcas.studio import BatchPlan
from aptcas.unified_export import bundle

def independent_free(a,b,kb,l,kl):
    # Log-space bisection on the conserved A equation; independent of scipy and AptCas.
    lo,hi=-690.,0.
    for _ in range(180):
        mid=(lo+hi)/2; af=a*math.exp(mid)
        if af+b*af/(kb+af)+l*af/(kl+af)>a:hi=mid
        else:lo=mid
    return 100*kb/(kb+a*math.exp((lo+hi)/2))

def check_result(result):
    c=result['config']; rows=result['candidates']; factor={'nM':1.,'uM':1000.}[c['target_unit']]; a,b=c['a_nM'],c['b_nM']; n=0; max_err=0.; max_res=0.
    for q in rows:
        for p in q['curve']:
            l=p['input_target']*factor*c['sample_uL']/c['recognition_uL'];kl=c['target_kd']*factor
            expected=independent_free(a,b,q['KdB_nM'],l,kl); max_err=max(max_err,abs(expected-p['total_free_B_pct']));n+=1
            res=max(abs((p['A_free_nM']+p['AB_nM']+p['AL_nM'])/a-1),abs((p['B_free_nM']+p['AB_nM'])/b-1),abs((p['L_free_nM']+p['AL_nM'])/l-1) if l else 0.)
            max_res=max(max_res,res)
    assert max_err<1e-8 and max_res<1e-8
    return dict(records=len(rows),dose_points=n,max_abs_error_pp=max_err,max_relative_mass_residual=max_res)

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=ROOT/'qa/rc3/public_validation.json');p.add_argument('--archive-dir',type=Path,default=ROOT/'qa/rc3');a=p.parse_args();a.archive_dir.mkdir(parents=True,exist_ok=True)
    rows=[]
    for name in ['ATP_27','OTA_1_12_2','TBA1']:
        c=json.loads((ROOT/'examples'/(name+'_offset.json')).read_text());r=screen(c,'offset');o=c['offset'];n=len(c['aptamer']);expected=sum((n-l+1)*(1 if l==o['total_length'] else 2) for l in range(o['core_min'],o['core_max']+1));assert len(r['candidates'])==expected
        trans=str.maketrans('ACGT','TGCA');assert all(q['core_B']==c['aptamer'][q['start1']-1:q['end1']].translate(trans)[::-1] and len(q['blocker'])==24 for q in r['candidates']);rows.append(dict(case=name,independent_geometry_count=expected,**check_result(r)))
    c=json.loads((ROOT/'examples/ATP_27_variants.json').read_text());p=BatchPlan(c,'variants',(1,12),batch_size=500);seen=set();counts=collections.Counter();batches=[];data=[]
    while p.has_more:
        r=p.next();v=r['candidates'];keys={q['design_sha256'] for q in v};assert len(keys)==len(v) and not seen&keys;seen.update(keys);counts.update(q['edit_type'] for q in v);assert all(q['KdB_nM'] is None and not q['curve'] for q in v);data+=v;batches.append(len(v))
    # 1 reference + 12*3 single + C(12,2)*9 double + 11*(4+16) insertions + 12+11 deletions + internal-loop alternatives (independently enumerate permitted noncanonical replacements at selected site).
    # Loop count comes from the two original bases: 3 alternatives per base for a 2x2 loop, hence 9.
    expected=1+12*3+math.comb(12,2)*9+11*(4+16)+12+11+9
    assert len(data)==expected,(len(data),expected,counts)
    with (a.archive_dir/'ATP_variants_DESIGN_ONLY.csv').open('w',newline='',encoding='utf-8') as f:
        fields=['candidate','edit_type','operation','blocker','design_sha256','KdB_nM','overall_status'];w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(data)
    result=dict(environment=environment(),status='PASS',scope='Conditional equilibrium; independent bisection and combinatorial counts; no experimental displacement data.',offset_cases=rows,variants=dict(records=len(data),independent_count=expected,batches=batches,edit_counts=dict(counts),unique_designs=len(seen),affinity_NA=len(data)))
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
