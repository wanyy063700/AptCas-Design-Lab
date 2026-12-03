"""Run ACTUAL installed engines; skipped engines are never reported as PASS.
Exit 0: requested installed engines passed; 1: execution failed; 2: no actual test ran.
Numerical smoke tests do not constitute experimental/scientific validation.
"""
import argparse,json,sys,traceback,math
from pathlib import Path
from aptcas.engines import capabilities,run_engine,Conditions,melting_scan
from aptcas.sequences import revcomp

def main():
    p=argparse.ArgumentParser();p.add_argument('--engine',choices=['all','vienna','nupack'],default='all');p.add_argument('--out',default='backend_selftest_result.json');args=p.parse_args()
    report={'capabilities':capabilities(),'checks':[],'purpose':'Actual numerical smoke tests; not experimental validation'}
    a='AGTCGATCGTACGCTAGCTACGTA';ref=revcomp(a)
    def check(name,engine,fn):
        try: report['checks'].append({'engine':engine,'case':name,'status':'PASS','details':fn()})
        except Exception:report['checks'].append({'engine':engine,'case':name,'status':'FAIL','error':traceback.format_exc()})
    def run_case(aa,b,ma,mb,eng):
        r=run_engine(aa,b,ma,mb,Conditions(),eng);ab=r['complexes']['AB']
        assert ab['status']=='OK';assert math.isfinite(ab['association_DeltaG_kcal_mol']);assert ab['association_DeltaG_kcal_mol']<0
        assert 0<=r['equilibrium']['concentrations_M'].get('AB',0)<=1.00001e-7
        assert r['equilibrium']['max_relative_mass_error']<1e-5
        assert len(r['pair_probabilities'])>0
        return {'AB_structure':ab['structure'],'association_DeltaG':ab['association_DeltaG_kcal_mol'],'probability_scope':r['pair_probability_scope']}
    if args.engine in ('all','vienna') and report['capabilities']['vienna']['installed']:
        try:
            import RNA
            RNA.params_load_DNA_Mathews2004()
            md=RNA.md();md.temperature=25.;md.salt=.11
            fc=RNA.fold_compound(a+'&'+ref,md,RNA.OPTION_MFE|RNA.OPTION_PF)
            _,mfe=fc.mfe();fc.exp_params_rescale(mfe);raw=fc.pf_dimer()
            report['vienna_raw_pf_dimer']={'type':type(raw).__name__,'repr':repr(raw), 'named_fields':{k:float(getattr(raw,k)) for k in ('FA','FB','FAB','FcAB','F0AB') if hasattr(raw,k)}}
        except Exception:report['vienna_raw_pf_dimer']={'error':traceback.format_exc()}
    for eng,info in report['capabilities'].items():
        if args.engine not in ['all',eng]:continue
        if not info['installed']:
            report['checks'].append({'engine':eng,'status':'SKIPPED_LICENSE_DISABLED' if info.get('license_disabled') else 'SKIPPED_NOT_INSTALLED'});continue
        for material in ('DNA','RNA'):
            aa=a if material=='DNA' else a.replace('T','U');bb=ref if material=='DNA' else ref.replace('T','U')
            for name,b in [('REF',bb),('bulge2',bb[:10]+('TT' if material=='DNA' else 'UU')+bb[10:])]:
                check(material+'_'+name,eng,lambda aa=aa,b=b,mat=material,e=eng:run_case(aa,b,mat,mat,e))
        if eng=='nupack':
            check('RNA_DNA_mixed',eng,lambda:run_case(a.replace('T','U'),ref,'RNA','DNA','nupack'))
            check('DNA_RNA_mixed',eng,lambda:run_case(a,ref.replace('T','U'),'DNA','RNA','nupack'))
        check('temperature_scan_3points',eng,lambda e=eng:melting_scan(a,ref,'DNA','DNA',Conditions(),e,20,80,3))
    passed=sum(x['status']=='PASS' for x in report['checks']);failed=sum(x['status']=='FAIL' for x in report['checks'])
    report['actual_passed']=passed;report['actual_failed']=failed
    report['overall']='FAIL' if failed else 'PASS_SMOKE_ONLY' if passed else 'NO_ENGINE_TEST_RAN'
    Path(args.out).write_text(json.dumps(report,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps(report,ensure_ascii=False,indent=2));return 1 if failed else 0 if passed else 2
if __name__=='__main__':sys.exit(main())
