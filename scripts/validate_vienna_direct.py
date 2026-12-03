"""Cross-check AptCas against direct ViennaRNA 2.7.2 calls; not experimental validation.
Independent energy extraction for the observed 2.7.2 SWIG four-energy layout.
Unknown layout/version returns failure instead of treating a mock or unknown energy as a pass.
"""
import argparse,json,math,sys,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from aptcas.engines import Conditions,run_engine
from aptcas.provenance import environment

def direct(RNA,a,b,material,c):
    if material=='DNA':RNA.params_load_DNA_Mathews2004()
    else:RNA.params_load_RNA_Turner2004()
    md=RNA.md();md.temperature=c.celsius;md.salt=c.sodium_M;md.dangles=2;md.compute_bpp=1;md.gquad=0;md.uniq_ML=1
    def energies(seq,dimer=False):
        f=RNA.fold_compound(seq,md,RNA.OPTION_MFE|RNA.OPTION_PF);ss,mfe=f.mfe();f.exp_params_rescale(mfe)
        return float(mfe),f.pf_dimer() if dimer else f.pf()
    ma,pa=energies(a);mb,pb=energies(b);mfe,raw=energies(a+'&'+b,True)
    if all(hasattr(raw,k) for k in ('FA','FB','FcAB','FAB')):fa,fb,fc,fab=[float(getattr(raw,k)) for k in ('FA','FB','FcAB','FAB')]
    elif isinstance(raw,(list,tuple)) and len(raw)==5 and isinstance(raw[0],str):fa,fb,fc,fab=map(float,raw[1:])
    else:raise ValueError('Unknown direct pf_dimer layout: '+repr(raw))
    assert abs(fa-float(pa[1]))<.05 and abs(fb-float(pb[1]))<.05
    rt=.00198720425864083*(c.celsius+273.15);sep=fa+fb
    # Connected and disconnected partition functions add; check raw field assignment.
    mixed=min(sep,fc)-rt*math.log1p(math.exp(-abs(sep-fc)/rt))
    assert abs(mixed-fab)<.05,(raw,mixed)
    dg=fc-fa-fb;return dict(mfe=mfe,association_DeltaG=dg,Kd_nM=math.exp(dg/rt)*1e9,raw=repr(raw),FA=fa,FB=fb,FcAB=fc,FAB=fab)

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);args=p.parse_args();report=dict(environment=environment(),scope='Actual direct Python binding cross-check, not independent physical model and not experimental validation',cases=[])
    try:
        import RNA
    except ImportError as e:
        report.update(status='SKIPPED_NOT_INSTALLED',reason=str(e));code=2
    else:
        report['RNA_version']=str(RNA.__version__);code=0
        for material in ['DNA','RNA']:
            seq='ACCTGGGGGAGTATTGCGGAGGAAGGT';comp=str.maketrans('ACGT','TGCA');
            for name,start,n,edit in [('perfect',0,12,'none'),('bulge',5,12,'ins'),('mismatch',7,10,'sub')]:
                a=seq; b=seq[start:start+n].translate(comp)[::-1]
                if edit=='ins':b=b[:5]+'TT'+b[5:]
                if edit=='sub':b=b[:4]+next(x for x in 'ACGT' if x!=b[4])+b[5:]
                if material=='RNA':a=a.replace('T','U');b=b.replace('T','U')
                try:
                    c=Conditions(celsius=25.,sodium_M=.1,magnesium_M=0.,a_nM=150.,b_nM=100.);ref=direct(RNA,a,b,material,c);got=run_engine(a,b,material,material,c,'vienna')['complexes']['AB'];dg_err=abs(ref['association_DeltaG']-got['association_DeltaG_kcal_mol']);mfe_err=abs(ref['mfe']-got['MFE_kcal_mol']);kd_rel=abs(ref['Kd_nM']/got['Kd_model_nM']-1)
                    assert dg_err<1e-6 and mfe_err<1e-6 and kd_rel<1e-5
                    report['cases'].append(dict(material=material,design=name,status='PASS',direct=ref,aptcas_DeltaG=got['association_DeltaG_kcal_mol'],DeltaG_abs_error=dg_err,MFE_abs_error=mfe_err,Kd_relative_error=kd_rel))
                except Exception:
                    code=1;report['cases'].append(dict(material=material,design=name,status='FAIL',error=traceback.format_exc()))
        report['status']='PASS' if code==0 else 'FAIL'
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2));return code
if __name__=='__main__':sys.exit(main())
