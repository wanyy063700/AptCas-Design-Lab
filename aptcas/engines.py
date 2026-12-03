"""Real optional backends. No fallback fabricated folding energy.
ViennaRNA >=2.7.2: homogeneous DNA/RNA. NUPACK connector retired from RC3 pending separate authorization.
Reference: SOURCES.md. External engine execution is distinct from code-level tests.
"""
from dataclasses import dataclass, asdict
import importlib, importlib.util, math, threading, re
import numpy as np
from .structure import normalized_db, analyze_structure, pair_table
from .equilibrium import R_KCAL, dimer_reactions, mass_balance, kd_from_dg
LOCK=threading.RLock()

class EngineUnavailable(RuntimeError):pass
class UnsupportedConditions(ValueError):pass

@dataclass
class Conditions:
    celsius:float=37.0
    sodium_M:float=1.0
    magnesium_M:float=0.0
    a_nM:float=100.0
    b_nM:float=100.0
    allow_reference:bool=False
    def validate(self):
        if not all(math.isfinite(x) for x in (self.celsius,self.sodium_M,self.magnesium_M,self.a_nM,self.b_nM)):
            raise ValueError('条件必须是有限数值。')
        if not 0<=self.celsius<=95 or not 0.01<=self.sodium_M<=1.1 or not 0<=self.magnesium_M<=0.2:
            raise ValueError('输入边界：温度0..95°C, Na 0.01..1.1 M, Mg 0..0.2 M。后端另有模型限制。')
        if not 0<self.a_nM<=1e7 or not 0<self.b_nM<=1e7:raise ValueError('A/B浓度必须>0且≤1e7 nM。')


def capabilities():
    out={}
    for name,module in [('vienna','RNA')]:
        try:
            m=importlib.import_module(module); version=str(getattr(m,'__version__','unknown'))
            out[name]={'installed':True,'version':version,'error':''}
        except Exception as e:out[name]={'installed':False,'version':None,'error':str(e)}
    out['nupack']={'installed':False,'version':None,'error':'Disabled in RC3 pending separate NUPACK authorization; not an installation check.','license_disabled':True}
    return out


def pick_backend(preferred,ma,mb):
    caps=capabilities()
    if preferred=='none': return None
    if preferred!='auto':
        if preferred not in caps:raise ValueError('backend须auto/vienna/nupack/none')
        if not caps[preferred]['installed']:raise EngineUnavailable(f'{preferred}未安装或加载失败：{caps[preferred]["error"]}')
        return preferred
    order=[] if ma!=mb else ['vienna']
    for k in order:
        if caps[k]['installed']:return k
    raise EngineUnavailable('No applicable enabled structure engine. Install ViennaRNA for homogeneous materials; mixed DNA/RNA is design-only in RC3. No fallback energy.')


def _finite_energy(v):
    v=float(v)
    if not math.isfinite(v) or abs(v)>9000: raise ArithmeticError('引擎能量无效/无可行连接结构/溢出。')
    return v


def parse_dimer_pf(value, expected_monomers=None, celsius=37., layout=None, return_layout=False):
    """Accept named energy objects and SWIG's flat/nested four/five-energy payloads.

    The C fields are F0AB, FAB, FcAB, FA, FB. Python bindings may omit
    F0AB and prefix a structure. Check alternative layouts against the
    independently folded monomer energies; for AB also check the partition
    identity Z(all) = Z(A) Z(B) + Z(connected). Never turn MFE into PF energy.
    For AA/BB reuse the verified AB layout on the same engine invocation.
    """
    from numbers import Real
    from collections.abc import Mapping
    required=('FA','FB','FcAB','FAB')
    all_fields=('F0AB','FAB','FcAB','FA','FB')
    raw_repr=repr(value)[:700]
    def named(v):
        if isinstance(v,Mapping) and all(k in v for k in required):
            return {k:float(v[k]) for k in all_fields if k in v}
        if all(hasattr(v,k) for k in required):
            return {k:float(getattr(v,k)) for k in all_fields if hasattr(v,k)}
        return None
    def unpack(v):
        n=named(v)
        if n is not None:return n,None
        if isinstance(v,(str,bytes)):raise TypeError('structure is not energy data')
        a=list(v)
        if a and isinstance(a[0],(str,bytes)):a=a[1:]
        if a and isinstance(a[-1],(str,bytes)):a=a[:-1]
        if len(a)==1:return unpack(a[0])
        if len(a) in (4,5) and all(isinstance(x,Real) for x in a):return None,tuple(map(float,a))
        raise TypeError('expected a named dimer object or four/five numeric fields')
    def fail(reason):
        raise RuntimeError(f'Vienna pf_dimer 接口: {reason}; raw type={type(value).__name__}; raw={raw_repr}. 请保留此信息或运行 backend_selftest.py --engine vienna。')
    try:n,seq=unpack(value)
    except (ValueError,TypeError,OverflowError,AttributeError) as e:fail(str(e))
    def finish(d,k):
        if expected_monomers is not None:
            ea,eb=expected_monomers
            if not all(math.isfinite(d[x]) for x in ('FA','FB')) or abs(d['FA']-ea)>0.05 or abs(d['FB']-eb)>0.05:
                fail('单体能量字段与独立折叠不符')
        return (d,k) if return_layout else d
    if n is not None:return finish(n,'named')
    if layout is not None and layout!='named':
        if len(layout)!=len(seq):fail('AB/AA/BB返回字段数量不一致')
        return finish(dict(zip(layout,seq)),layout)
    # Candidate layouts: C structure order; Python four-field order; optional
    # F0AB at either end. Alternative orders are checked, not blindly used.
    layouts=([('FA','FB','FcAB','FAB'),('FA','FB','FAB','FcAB'),('FAB','FcAB','FA','FB'),('FcAB','FAB','FA','FB')] if len(seq)==4 else
        [all_fields,('FA','FB','FcAB','FAB','F0AB'),('FA','FB','FAB','FcAB','F0AB'),('F0AB','FA','FB','FcAB','FAB'),('F0AB','FA','FB','FAB','FcAB')])
    if expected_monomers is None:
        # Public legacy helper; production calls always provide monomer checks.
        return finish(dict(zip(layouts[0],seq)),layouts[0])
    ea,eb=expected_monomers;rt=R_KCAL*(celsius+273.15);valid=[]
    for i,k in enumerate(layouts):
        d=dict(zip(k,seq))
        if not all(math.isfinite(d[x]) for x in required):continue
        monoerr=max(abs(d['FA']-ea),abs(d['FB']-eb))
        if monoerr>0.05:continue
        # Stable logsumexp; connected states and separated states make all states.
        sep=d['FA']+d['FB'];conn=d['FcAB'];g=min(sep,conn)
        expected_all=g-rt*math.log1p(math.exp(-abs(sep-conn)/rt))
        err=abs(d['FAB']-expected_all)
        if err>0.05 or d['FAB']>min(sep,conn)+1e-5:continue
        valid.append((err,monoerr,i,d,k))
    if not valid:fail('无法通过单体与配分函数一致性校验')
    valid.sort(key=lambda t:t[:3]);best=valid[0]
    # If layouts yield materially different connected energies, refuse to
    # report an ambiguous Kd rather than manufacture a number.
    close=[v for v in valid if v[0]<=best[0]+1e-4 and v[1]<=best[1]+1e-4]
    if any(abs(v[3]['FcAB']-best[3]['FcAB'])>0.01 for v in close):fail('返回布局歧义，无法唯一确认连接态能量')
    return finish(best[3],best[4])

def _pair_rows(matrix,n,one_based=True,cutoff=1e-5):
    a=np.asarray(matrix,float)
    if one_based:
        if a.shape!=(n+1,n+1):raise RuntimeError(f'BPP矩阵尺寸不符:{a.shape}')
        a=a[1:,1:]
    if a.shape!=(n,n):raise RuntimeError('BPP矩阵尺寸不符')
    # RNAlib uses upper triangle; NUPACK is symmetric. Never add both triangles.
    rows=[]
    for i in range(n):
        for j in range(i+1,n):
            p=float(a[i,j])
            if not math.isfinite(p) or p<-1e-8 or p>1+1e-6:raise RuntimeError('非法配对概率')
            if p>=cutoff:rows.append({'i':i+1,'j':j+1,'probability':min(1.,max(0.,p))})
    return rows


def _vienna_model(RNA,material,cond):
    if material=='DNA':RNA.params_load_DNA_Mathews2004()
    else:RNA.params_load_RNA_Turner2004()
    md=RNA.md();md.temperature=cond.celsius;md.dangles=2;md.compute_bpp=1;md.gquad=0
    if hasattr(md,'uniq_ML'):md.uniq_ML=1
    if not hasattr(md,'salt') and abs(cond.sodium_M-1.021)>1e-9:
        raise UnsupportedConditions('此ViennaRNA不提供salt设置；要求2.7.2+，不忽略Na输入。')
    if hasattr(md,'salt'):md.salt=cond.sodium_M
    return md


def vienna_analyze(a,b,ma,mb,cond,designed_db=None):
    cond.validate()
    if ma!=mb:raise UnsupportedConditions('Vienna后端不把RNA/DNA混合链当成同材料；RC3 混合材料仅设计。')
    RNA=importlib.import_module('RNA')
    ver=re.match(r'^(\d+)\.(\d+)\.(\d+)',str(getattr(RNA,'__version__','')))
    if not ver or tuple(map(int,ver.groups()))<(2,7,2):
        raise UnsupportedConditions('此适配器要求可核对版本的ViennaRNA>=2.7.2；不使用旧版mfe()语义。')
    notes=[];effective=Conditions(**asdict(cond))
    if cond.magnesium_M!=0:
        if not cond.allow_reference:raise UnsupportedConditions('Vienna当前接口不建模Mg效应；使用实测Kd，或明确允许Mg=0参考情景。')
        effective.magnesium_M=0.;notes.append('REFERENCE_CONDITIONS: requested Mg omitted by explicit opt-in; not assay prediction.')
    if a==b:raise UnsupportedConditions('A与B完全相同，不能当作两种可区分物种；请使用单种同源二聚体专用模型。')
    with LOCK:
        md=_vienna_model(RNA,ma,effective)
        def fc(seq):return RNA.fold_compound(seq,md,RNA.OPTION_MFE|RNA.OPTION_PF)
        monos={}
        for name,seq in [('A',a),('B',b)]:
            f=fc(seq);ss,mfe=f.mfe();f.exp_params_rescale(mfe);pf=f.pf()
            energy=_finite_energy(pf[1]);monos[name]={'sequence':seq,'structure':str(ss),'MFE_kcal_mol':float(mfe),'ensemble_kcal_mol':energy}
        complexes={};dgs={};bpp=[];expected_energy=None;pf_layout=None
        for name,s1,s2 in [('AB',a,b),('AA',a,a),('BB',b,b)]:
            f=fc(s1+'&'+s2)
            # mfe() in 2.7 computes connected-complex MFE, independently of free monomers.
            ss,mfe=f.mfe();ss=normalized_db(str(ss),[len(s1),len(s2)])
            f.exp_params_rescale(mfe)
            raw_pf=f.pf_dimer()
            # Validate the AB layout against independent monomers; reuse it for
            # homo-dimers, where FA and FB are identical.
            ea=monos['A' if name!='BB' else 'B']['ensemble_kcal_mol']
            eb=monos['B' if name=='AB' or name=='BB' else 'A']['ensemble_kcal_mol']
            pf,pf_layout=parse_dimer_pf(raw_pf,(ea,eb),effective.celsius,pf_layout,True)
            if abs(pf['FA']-ea)>0.05 or abs(pf['FB']-eb)>0.05:
                raise RuntimeError('Vienna PF单体字段与单独折叠不一致；不进行Kd换算。')
            try:
                g=_finite_energy(pf['FcAB']);dg=g-pf['FA']-pf['FB'];_finite_energy(mfe)
            except ArithmeticError:
                complexes[name]={'status':'NO_FINITE_CONNECTED_ENSEMBLE','structure':ss};dgs[name]=None;continue
            dgs[name]=dg
            complexes[name]={'status':'OK','structure':ss,'MFE_kcal_mol':float(mfe),
                             'connected_ensemble_kcal_mol':g,'association_DeltaG_kcal_mol':dg,
                             'Kd_model_nM':kd_from_dg(dg,effective.celsius)*1e9,'pf_fields':pf}
            if name=='AB':
                bpp=_pair_rows(f.bpp(),len(a)+len(b))
                if designed_db:
                    d=analyze_structure([a,b],[ma,mb],designed_db)
                    if not d['noncanonical_pairs']:
                        try:expected_energy=_finite_energy(f.eval_structure(d['db'].replace('&','')))
                        except (ValueError,ArithmeticError,RuntimeError):notes.append('Specified-structure energy unavailable; noncanonical/unsupported structure.')
        eq=mass_balance({'A':effective.a_nM*1e-9,'B':effective.b_nM*1e-9},dimer_reactions(dgs,effective.celsius))
    return {'engine':'ViennaRNA','version':str(getattr(RNA,'__version__','unknown')),
            'parameter_set':'DNA_Mathews2004' if ma=='DNA' else 'RNA_Turner2004',
            'conditions_requested':asdict(cond),'conditions_effective':asdict(effective),'notes':notes,
            'monomers':monos,'complexes':complexes,'equilibrium':eq,'pair_probabilities':bpp,
            'pair_probability_scope':'RNAcofold null ensemble (F0AB); NOT concentration-weighted tube occupancy nor conditional bound-AB probability.',
            'specified_structure_energy_kcal_mol':expected_energy,
            'scope':'Pseudoknot-free monomer/dimer ensemble. No protein, surface, Cas or modifications.'}


def nupack_analyze(*args, **kwargs):
    """Compatibility stub. The RC1 implementation is not shipped in RC3."""
    raise EngineUnavailable('NUPACK disabled in RC3 pending separate license authorization.')


def run_engine(a,b,ma,mb,conditions,backend='auto',designed_db=None):
    # Prefer a Mg-aware DNA engine rather than silently selecting the unsupported Vienna path.
    if backend=='auto' and ma==mb=='DNA' and conditions.magnesium_M>0 and capabilities()['nupack']['installed']:
        engine='nupack'
    else:engine=pick_backend(backend,ma,mb)
    if engine is None:return None
    return (vienna_analyze if engine=='vienna' else nupack_analyze)(a,b,ma,mb,conditions,designed_db)


def melting_scan(a,b,ma,mb,conditions,backend='auto',tmin=10,tmax=85,points=26):
    if not 0<=tmin<tmax<=95 or not 3<=points<=61:raise ValueError('扫描温度0..95°C，点数3..61。')
    rows=[];crossings=[]
    for t in np.linspace(tmin,tmax,points):
        c=Conditions(**{**asdict(conditions),'celsius':float(t)})
        r=run_engine(a,b,ma,mb,c,backend)
        if r is None:raise EngineUnavailable('温度扫描需要真实结构引擎。')
        ab=r['equilibrium']['concentrations_M'].get('AB',0.)
        f=ab/(min(c.a_nM,c.b_nM)*1e-9)
        rows.append({'temperature_C':float(t),'AB_nM':float(ab*1e9),'AB_fraction_of_limiting_strand':float(f)})
    for x,y in zip(rows,rows[1:]):
        a0=x['AB_fraction_of_limiting_strand']-.5;b0=y['AB_fraction_of_limiting_strand']-.5
        if a0==0:crossings.append(x['temperature_C'])
        elif a0*b0<0:
            crossings.append(x['temperature_C']+(y['temperature_C']-x['temperature_C'])*(-a0)/(b0-a0))
    if rows[-1]['AB_fraction_of_limiting_strand']==.5:crossings.append(rows[-1]['temperature_C'])
    monotone=all(y['AB_fraction_of_limiting_strand']<=x['AB_fraction_of_limiting_strand']+1e-4 for x,y in zip(rows,rows[1:]))
    return {'rows':rows,'half_occupancy_crossings_C':crossings,
            'apparent_T_half_C':crossings[0] if len(crossings)==1 and monotone else None,
            'monotone_nonincreasing':monotone,
            'definition':'AB/min(A_total,B_total)=0.5 in monomer/dimer tube; interpolated apparent transition, not a two-state NN Tm.'}
