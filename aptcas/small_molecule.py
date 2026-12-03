"""AptCas 0.5 small-molecule screening. All outputs are conditional design/model outputs.
DNA/DNA local nearest-neighbor estimates are explicitly separate from whole-strand ensembles.
Concentrations in the competition solver are nM, not M. Input target units are explicit.
"""
from __future__ import annotations
import copy, itertools, math, re
from dataclasses import asdict
from scipy.optimize import brentq
from Bio.SeqUtils import MeltingTemp as mt
from .sequences import clean_sequence, revcomp, complement
from .structure import analyze_structure, pair_table
from .engines import Conditions, run_engine, capabilities, melting_scan
from .equilibrium import R_KCAL
from .cas import guide_design

ATP_27='ACCTGGGGGAGTATTGCGGAGGAAGGT'
# Deterministic software fixtures, no claimed target affinity. Seed 314159.
SYNTHETIC_42='CGGAAGGCCACCCGACGGGTGGCAAGGCCGAAAGGCCACATC'
SYNTHETIC_47='TACTG'+SYNTHETIC_42
ATP_KD_NOTE='Illustrative 6 uM transfer: 10.1038/s41467-023-38105-4; sequence 10.1038/s41598-017-06858-w; not calibrated for this construct or buffer.'
UNIT_NM={'pM':1e-3,'nM':1.,'uM':1e3,'µM':1e3,'μM':1e3,'mM':1e6,'M':1e9}
DISCLAIMER=('CONDITIONAL MODEL ONLY — not experimental displacement, Cas activity or validated affinity. '
            'Mutually exclusive 1:1 binding; no ternary state, homodimers, target-dependent folding or kinetics.')
NN_SCOPE=('Isolated local duplex, Biopython DNA_NN3; Mg-aware Tm uses saltcorr=7; '
          'DeltaG/Kd use monovalent entropy correction with Mg=0, no tails or aptamer folding. '
          'Not a whole-aptamer affinity. Mismatched local Kd is not estimated.')

def defaults():
    return dict(schema='AptCas.SmallMolecule.v0.5', title='ATP 27 nt (illustrative)',
        aptamer=ATP_27, target_name='ATP', target_unit='uM', target_kd=6.,
        target_kd_note=ATP_KD_NOTE,
        target_doses=[0,1,3,6,15,30,60], focus_dose=15., sample_uL=10., recognition_uL=20., cas_uL=100.,
        a_nM=150., b_nM=100., celsius=25., na_mM=100., k_mM=0., mg_mM=0.,
        salt_sweep_mM=[100,200,300,500], target_kd_sensitivity=[3.,6.,12.],
        start_min=1, start_max=0, length_min=8, length_max=14, max_mismatches=0,
        mismatch_positions='1,-1', extension_5='', extension_3='', spacer_length=20,
        backend='local_nn_reference', max_engine_jobs=100, max_generated=5000,
        max_blank_pct=5., min_net_pp=0.5, goal_total_pct=50., measured_kdb_rows=[], measured_kdb_note='', export_top=20)

def finite(x, name, lo=None, hi=None, positive=False):
    v=float(x)
    if not math.isfinite(v) or (positive and v<=0) or (lo is not None and v<lo) or (hi is not None and v>hi):
        raise ValueError(f'{name}: 数值超出范围')
    return v

def ints(x,name,lo,hi):
    v=finite(x,name,lo,hi)
    if v!=int(v):raise ValueError(f'{name}: 需要整数')
    return int(v)

def unit_nM(value,unit):
    if unit not in UNIT_NM:raise ValueError('浓度单位须为 pM/nM/uM/mM/M')
    return finite(finite(value,'浓度',0)*UNIT_NM[unit],'换算后浓度 nM',0)

def _state(a,b,kb,l,kl):
    """Finite total target, including target depletion. Root of A mass balance in [0,1]."""
    a,b,kb,kl=[finite(v,n,positive=True) for n,v in zip(('A','B','KdB','KdL'),(a,b,kb,kl))]
    l=finite(l,'L',0)
    def fun(x):
        af=a*x
        return x+(b/a)*(af/(kb+af))+(l/a)*(af/(kl+af))-1
    # Log-scale root resolves very tight binding without losing the free-A root.
    lx=brentq(lambda z:fun(math.exp(z)),-690.,0.,xtol=1e-12,rtol=1e-14)
    af=a*math.exp(lx); ab=b*af/(kb+af); al=l*af/(kl+af)
    bf=b*kb/(kb+af); lf=l*kl/(kl+af)
    err=max(abs((af+ab+al)/a-1),abs((bf+ab)/b-1),abs((lf+al)/l-1) if l else 0.)
    if err>1e-7:raise ArithmeticError(f'质量守恒误差 {err:g}')
    return dict(A_free_nM=af,B_free_nM=bf,L_free_nM=lf,AB_nM=ab,AL_nM=al,mass_error=err)

def competition_curve(a,b,kb,kl,doses,unit,sample_uL,recognition_uL,cas_uL):
    """KdL in same unit as input target doses; KdB, A, B in nM. Zero target supported."""
    d=finite(sample_uL,'样本体积',positive=True)/finite(recognition_uL,'识别体积',positive=True)
    cas_uL=finite(cas_uL,'Cas体积',positive=True)
    if d>1 or cas_uL<float(recognition_uL):raise ValueError('须满足样本体积≤识别体积≤Cas体积')
    kl_nM=unit_nM(kl,unit)
    blank=_state(a,b,kb,0,kl_nM)
    blankpct=100*blank['B_free_nM']/b
    rows=[]
    for dose in doses:
        dose=finite(dose,'输入靶标剂量',0)
        ln=unit_nM(dose,unit)*d
        z=_state(a,b,kb,ln,kl_nM);freepct=100*z['B_free_nM']/b
        net=z['B_free_nM']-blank['B_free_nM']
        rows.append(dict(input_target=dose,target_unit=unit,recognition_target=dose*d,
            cas_target_nominal=dose*sample_uL/cas_uL,target_Kd=kl,KdB_nM=kb,
            **z,blank_free_B_pct=blankpct,hybridized_blank_pct=100-blankpct,
            total_free_B_pct=freepct,net_release_nM=net,net_release_pp=100*net/b,
            displacement_pct_of_initial_AB=(100*net/blank['AB_nM'] if blank['AB_nM']>b*1e-12 else None)))
    return rows

def feasibility(c):
    """Max total release at focus dose under the blank constraint in this reduced model.
    NOT a sequence prediction, kinetics estimate, or bound on real assays.
    """
    a,b=c['a_nM'],c['b_nM'];f=c['max_blank_pct']/100;floor=max(0.,1-a/b)
    out=dict(blank_floor_pct=100*floor,blank_limit_pct=c['max_blank_pct'],focus_dose=c['focus_dose'],target_unit=c['target_unit'],goal_total_pct=c['goal_total_pct'],
             scope='1:1 exclusive equilibrium upper bound on TOTAL free B given blank constraint; not a bound on real assays or net-release optimum.')
    if f<=floor or f<=0:
        out.update(status='NO_FINITE_POSITIVE_KDB_MEETS_BLANK',max_KdB_nM=None,max_focus_total_pct=None,goal_possible_in_model=False)
    elif f>=1:
        out.update(status='UNCONSTRAINED_BLANK',max_KdB_nM=None,max_focus_total_pct=100.,goal_possible_in_model=c['goal_total_pct']<100)
    else:
        ab=b*(1-f);kb=(a-ab)*(b-ab)/ab
        q=competition_curve(a,b,kb,c['target_kd'],[c['focus_dose']],c['target_unit'],c['sample_uL'],c['recognition_uL'],c['cas_uL'])[0]
        mx=q['total_free_B_pct'];out.update(status='CONDITIONAL_BOUND',max_KdB_nM=kb,max_focus_total_pct=mx,goal_possible_in_model=mx+1e-9>=c['goal_total_pct'])
    return out

def core_nn(a_core,b_core,cfg):
    """Actual local Tm_NN computation, plus perfect-duplex 1M association reference."""
    a=clean_sequence(a_core,'DNA');b=clean_sequence(b_core,'DNA')
    if len(a)!=len(b):raise ValueError('局部模型仅支持等长窗口')
    # Tm_NN strict mode may reject unparameterized mismatch neighborhoods. Do not replace with estimates.
    out=dict(local_Tm_C=None,local_DeltaG_ref_kcal_mol=None,local_Kd_ref_nM=None,nn_status='OK',nn_scope=NN_SCOPE)
    if len(a)>80:
        out['nn_status']='Local short-duplex NN reference limited to <=80 nt; use full engine'
        return out
    try:
        if a==revcomp(a) and a==b:raise ValueError('局部窗口自互补；独立双链近似不适用')
        v=mt.Tm_NN(a,c_seq=b[::-1],nn_table=mt.DNA_NN3,strict=True,
            dnac1=max(cfg['a_nM'],cfg['b_nM']),dnac2=min(cfg['a_nM'],cfg['b_nM']),
            Na=cfg['na_mM'],K=cfg['k_mM'],Mg=cfg['mg_mM'],saltcorr=7)
        if not math.isfinite(v):raise ValueError('Tm 非有限')
        out['local_Tm_C']=float(v)
    except Exception as exc:out['nn_status']='Tm unavailable: '+str(exc)
    if b!=revcomp(a):
        out['nn_status']+='; mismatch: local DeltaG/Kd NA'
        return out
    if a==b:
        out['nn_status']+='; self-complementary core: local DeltaG/Kd NA'
        return out
    # SantaLucia nearest-neighbor table; distinguishable non-self-complementary strands.
    tab=mt.DNA_NN3
    h,s=tab['init'];t=tab['init_allA/T'] if not set(a)&set('GC') else tab['init_oneG/C'];h+=t[0];s+=t[1]
    for k in (a[0]=='T',a[-1]=='A'):
        if k:h+=tab['init_5T/A'][0];s+=tab['init_5T/A'][1]
    for end in (a[0],a[-1]):
        t=tab['init_A/T' if end in 'AT' else 'init_G/C'];h+=t[0];s+=t[1]
    comp=complement(a)
    for i in range(len(a)-1):
        key=a[i:i+2]+'/'+comp[i:i+2];t=tab[key] if key in tab else tab[key[::-1]];h+=t[0];s+=t[1]
    s+=mt.salt_correction(Na=cfg['na_mM'],K=cfg['k_mM'],Mg=0,method=5,seq=a)
    dg=h-(cfg['celsius']+273.15)*s/1000
    exponent=dg/(R_KCAL*(cfg['celsius']+273.15))
    kd=math.exp(exponent)*1e9 if -600<exponent<600 else None
    if kd is None:out['nn_status']+='; Kd outside numeric reference range'
    out.update(local_DeltaH_kcal_mol=h,local_DeltaS_ref_cal_mol_K=s,local_DeltaG_ref_kcal_mol=dg,local_Kd_ref_nM=kd)
    return out

def validate(raw):
    c=defaults();c.update(copy.deepcopy(raw))
    if c['schema']!='AptCas.SmallMolecule.v0.5':raise ValueError('不是0.5小分子配置')
    c['aptamer']=clean_sequence(c['aptamer'],'DNA')
    for k in ['extension_5','extension_3']:
        c[k]=clean_sequence(c[k],'DNA') if str(c[k]).strip() else ''
    n=len(c['aptamer']);c['start_min']=ints(c['start_min'],'start_min',1,n)
    c['start_max']=ints(c['start_max'],'start_max',0,n) or n
    c['length_min']=ints(c['length_min'],'length_min',4,n);c['length_max']=ints(c['length_max'],'length_max',c['length_min'],n)
    if c['start_max']<c['start_min']:raise ValueError('窗口起点范围错误')
    if c['length_max']+len(c['extension_5'])+len(c['extension_3'])>300:raise ValueError('Blocker长度过长')
    c['max_mismatches']=ints(c['max_mismatches'],'错配数',0,2);c['spacer_length']=ints(c['spacer_length'],'spacer',18,24)
    for k,hi in [('a_nM',1e7),('b_nM',1e7),('target_kd',1e9),('sample_uL',1e6),('recognition_uL',1e6),('cas_uL',1e6)]:c[k]=finite(c[k],k,positive=True,hi=hi)
    if not c['sample_uL']<=c['recognition_uL']<=c['cas_uL']:raise ValueError('体积关系错误')
    for k,lo,hi in [('celsius',0,95),('na_mM',10,1100),('k_mM',0,1100),('mg_mM',0,200),('max_blank_pct',0,100),('min_net_pp',0,100),('goal_total_pct',0,100),('focus_dose',0,1e9)]:c[k]=finite(c[k],k,lo,hi)
    if c['na_mM']+c['k_mM']>1100:raise ValueError('单价盐总浓度超过1.1 M')
    unit_nM(c['target_kd'],c['target_unit'])
    for k,positive,limit in [('target_doses',False,151),('target_kd_sensitivity',True,21),('salt_sweep_mM',True,21)]:
        if isinstance(c[k],str):c[k]=[x for x in re.split(r'[,;\s]+',c[k].strip()) if x]
        c[k]=sorted(set(finite(v,k,0,1e9,positive) for v in c[k]))
        if len(c[k])>limit:raise ValueError(f'{k}: 点数超过 {limit}')
    c['target_doses']=sorted(set([0.,c['focus_dose'],*c['target_doses']]))
    if c['backend'] not in ('local_nn_reference','nupack','vienna','none'):raise ValueError('未知后端')
    c['max_engine_jobs']=ints(c['max_engine_jobs'],'max_engine_jobs',1,2000);c['max_generated']=ints(c['max_generated'],'max_generated',1,20000)
    c['export_top']=ints(c['export_top'],'export_top',1,100)
    if not isinstance(c['measured_kdb_rows'],list):raise ValueError('Kd表必须是列表')
    for r in c['measured_kdb_rows']:
        r['candidate']=str(r['candidate']);r['KdB_nM']=finite(r['KdB_nM'],'指定KdB',positive=True)
        if not str(r.get('source','')).strip():raise ValueError('逐候选Kd必须注明实测/假设及条件来源')
    if len({r['candidate'] for r in c['measured_kdb_rows']})!=len(c['measured_kdb_rows']):raise ValueError('逐候选Kd ID重复')
    return c

def enumerate_candidates(c):
    a=c['aptamer']; out=[];ext5=c['extension_5'];ext3=c['extension_3']
    posraw=[int(x) for x in re.split(r'[,;\s]+',str(c['mismatch_positions']).strip()) if x]
    if 0 in posraw:raise ValueError('错配位置为1起始，-1表示末端，不能是0')
    for start in range(c['start_min'],c['start_max']+1):
        for length in range(c['length_min'],c['length_max']+1):
            ac=a[start-1:start-1+length]
            if len(ac)!=length:continue
            ref=revcomp(ac);positions=sorted(set((p-1 if p>0 else length+p) for p in posraw)) if posraw else list(range(length))
            positions=[p for p in positions if 0<=p<length]
            for m in range(c['max_mismatches']+1):
                for ix in itertools.combinations(positions,m):
                    for repl in itertools.product(*[[x for x in 'ACGT' if x!=ref[p]] for p in ix]):
                        bc=list(ref)
                        for p,x in zip(ix,repl):bc[p]=x
                        core=''.join(bc);b=ext5+core+ext3
                        suffix='REF' if not ix else '_'.join(f'{p+1}{x}' for p,x in zip(ix,repl))
                        name=f'W{start:03d}_L{length:02d}_{suffix}'
                        out.append(dict(candidate=name,start1=start,end1=start+length-1,core_length=length,core_A=ac,core_B=core,
                            blocker=b,blocker_length=len(b),mismatch_count=m,mismatch_positions_B_core=[p+1 for p in ix],
                            GC_pct=100*(b.count('G')+b.count('C'))/len(b)))
                        if len(out)>c['max_generated']:raise ValueError('候选数超过上限；缩小窗口/长度/错配位点。未静默截断。')
    if not out:raise ValueError('没有合法候选窗口')
    return out

def designed_db(c,r):
    a=['.']*len(c['aptamer']);b=['.']*len(r['blocker']);l=r['core_length'];s=r['start1']-1;ext=len(c['extension_5'])
    for i in range(l):
        j=l-1-i
        if r['core_B'][j]==complement(r['core_A'][i]):a[s+i]='(';b[ext+j]=')'
    return ''.join(a)+'&'+''.join(b)

def guides_for(c,r):
    """Enumerate all allowed starts at chosen spacer length, assess designed exposure only."""
    n=r['blocker_length'];k=c['spacer_length'];pt=pair_table(designed_db(c,r));a_len=len(c['aptamer']);out=[]
    if n<k:return []
    for start in range(1,n-k+2):
        g=guide_design(r['blocker'],'DNA','LbCas12a','ssDNA','ssDNA',k,start)[0]
        mask=[pt[a_len+i]<0 for i in range(start-1,start-1+k)]
        longest=max((len(x) for x in ''.join('1' if v else '0' for v in mask).split('0')),default=0)
        g.update(designed_unpaired_nt=sum(mask),designed_longest_unpaired_run=longest,
                 exposure_warning='Designed unpaired sites only; not RNP accessibility or measured background.')
        if r.get('predicted_db'):
            p=pair_table(r['predicted_db']);g['MFE_unpaired_nt']=sum(p[a_len+i]<0 for i in range(start-1,start-1+k))
        out.append(g)
    return sorted(out,key=lambda x:(x['designed_unpaired_nt'],x['designed_longest_unpaired_run'],x['coordinate_1']))

def evaluate(c,r,engine=None,allow_measured=True,include_guides=True):
    r=copy.deepcopy(r);r.update(core_nn(r['core_A'],r['core_B'],c));r['designed_db']=designed_db(c,r)
    r.update(engine_status='NOT_RUN',ensemble_Kd_nM=None,ensemble_DeltaG_kcal_mol=None,ensemble_A_MFE=None,ensemble_B_MFE=None,
             predicted_db=None,aptamer_mfe_db=None,blocker_mfe_db=None,thermo=None,KdB_nM=None,KdB_source='NA',curve=[],sensitivity=[])
    backend=engine or c['backend']
    if backend in ('nupack','vienna'):
        try:
            cond=Conditions(celsius=c['celsius'],sodium_M=(c['na_mM']+c['k_mM'])/1000,magnesium_M=c['mg_mM']/1000,a_nM=c['a_nM'],b_nM=c['b_nM'],allow_reference=False)
            t=run_engine(c['aptamer'],r['blocker'],'DNA','DNA',cond,backend,r['designed_db'])
            r['thermo']=t;r['engine_status']='COMPUTED '+t['engine']+' '+t['version'];ab=t['complexes'].get('AB',{});eq=t['equilibrium']['concentrations_M']
            r['ensemble_DeltaG_kcal_mol']=ab.get('association_DeltaG_kcal_mol');r['predicted_db']=ab.get('structure')
            r['ensemble_A_MFE']=t['monomers'].get('A',{}).get('MFE_kcal_mol');r['ensemble_B_MFE']=t['monomers'].get('B',{}).get('MFE_kcal_mol')
            r['aptamer_mfe_db']=t['monomers'].get('A',{}).get('structure');r['blocker_mfe_db']=t['monomers'].get('B',{}).get('structure')
            if min(eq.get('A',0),eq.get('B',0),eq.get('AB',0))>0:
                kb=eq['A']*eq['B']/eq['AB']*1e9
                if math.isfinite(kb) and kb>0:r['ensemble_Kd_nM']=kb
            r['KdB_nM']=r['ensemble_Kd_nM'];r['KdB_source']='ENSEMBLE_'+t['engine']+'_reduced_competition'
        except Exception as e:r['engine_status']=type(e).__name__+': '+str(e)
    elif backend=='local_nn_reference':
        r['engine_status']='LOCAL_NN_ONLY_NO_STRUCTURE';r['KdB_nM']=r['local_Kd_ref_nM'];r['KdB_source']='LOCAL_NN_MONOVALENT_REFERENCE_Mg0_NO_FOLDING' if r['KdB_nM'] is not None else 'NA'
    # Exact candidate ID and sequence guard; no transfer between construct/salt scenarios.
    if allow_measured:
        for q in c['measured_kdb_rows']:
            if q['candidate']==r['candidate']:
                if q.get('blocker')!=r['blocker'] or q.get('aptamer')!=c['aptamer']:
                    raise ValueError('指定Kd表序列与当前候选不符: '+r['candidate'])
                if q.get('conditions') and any(float(q['conditions'][k])!=c[k] for k in q['conditions']):
                    raise ValueError('指定Kd表条件与当前条件不符: '+r['candidate'])
                r['KdB_nM']=q['KdB_nM'];r['KdB_source']='USER_SUPPLIED: '+q['source'];break
    if r['KdB_nM'] is not None:
        r['curve']=competition_curve(c['a_nM'],c['b_nM'],r['KdB_nM'],c['target_kd'],c['target_doses'],c['target_unit'],c['sample_uL'],c['recognition_uL'],c['cas_uL'])
        f=next(q for q in r['curve'] if q['input_target']==c['focus_dose']);r['blank_pct']=f['blank_free_B_pct'];r['focus_total_pct']=f['total_free_B_pct'];r['focus_net_pp']=f['net_release_pp'];r['focus_displacement_pct']=f['displacement_pct_of_initial_AB']
        r['passes_model_filter']=r['blank_pct']<=c['max_blank_pct'] and r['focus_net_pp']>=c['min_net_pp']
    else:r.update(blank_pct=None,focus_total_pct=None,focus_net_pp=None,focus_displacement_pct=None,passes_model_filter=None)
    r['guides']=guides_for(c,r) if include_guides else []
    r['guide_status']='SEQUENCE_ONLY' if r['guides'] else 'NO_FULL_SPACER_WINDOW (add user-defined extension or change length)'
    return r

def screen(raw,progress=None):
    c=validate(raw);base=enumerate_candidates(c)
    if c['backend'] in ('nupack','vienna') and len(base)>c['max_engine_jobs']:
        raise ValueError(f'需要 {len(base)} 次完整引擎计算，超过设置上限 {c["max_engine_jobs"]}；缩小范围或提高上限。')
    if c['backend'] in ('nupack','vienna') and not capabilities()[c['backend']]['installed']:
        raise RuntimeError('所选引擎未安装；请安装或明确选择 local_nn_reference / none；不会静默降级。')
    if c['backend']=='vienna' and c['mg_mM']!=0:raise ValueError('Vienna完整引擎不支持Mg；设Mg=0参考情景或使用NUPACK。')
    rows=[]
    for i,r in enumerate(base):
        if progress and (i%10==0 or i==len(base)-1):progress(i,len(base),r['candidate'])
        rows.append(evaluate(c,r))
    # Sorting separates qualifying / nonqualifying / unavailable. Does not treat NA as zero.
    rows.sort(key=lambda r:(0 if r['passes_model_filter'] else 1 if r['passes_model_filter'] is False else 2,
                           -(r['focus_net_pp'] or 0),r['candidate']))
    if progress:progress(len(base),len(base),'done')
    return dict(config=c,candidates=rows,disclaimer=DISCLAIMER,feasibility=feasibility(c),engine_availability=capabilities(),unused_kdb_ids=sorted({q['candidate'] for q in c['measured_kdb_rows']}-{r['candidate'] for r in rows}))

def sensitivity(result,candidate):
    c=result['config'];r=next(x for x in result['candidates'] if x['candidate']==candidate)
    rows=[]
    if r['KdB_nM'] is not None:
        for kl in c['target_kd_sensitivity']:
            rows.extend({**q,'candidate':candidate,'KdB_source':r['KdB_source']} for q in competition_curve(c['a_nM'],c['b_nM'],r['KdB_nM'],kl,c['target_doses'],c['target_unit'],c['sample_uL'],c['recognition_uL'],c['cas_uL']))
    return rows

def salt_scan(result,candidate):
    c=result['config'];r=next(x for x in result['candidates'] if x['candidate']==candidate);rows=[]
    for na in c['salt_sweep_mM']:
        cc=validate({**c,'na_mM':na});rr=evaluate(cc,r,allow_measured=False,include_guides=False)
        rows.append(dict(candidate=candidate,Na_mM=na,K_mM=c['k_mM'],Mg_mM=c['mg_mM'],local_Tm_C=rr['local_Tm_C'],
            KdB_nM=rr['KdB_nM'],KdB_source=rr['KdB_source'],blank_pct=rr['blank_pct'],focus_net_pp=rr['focus_net_pp'],engine_status=rr['engine_status'],
            note='Target Kd held fixed as a sensitivity assumption; user Kd not transferred across salt conditions.'))
    return rows

def selected_melt(result,candidate):
    c=result['config'];r=next(x for x in result['candidates'] if x['candidate']==candidate)
    if c['backend'] not in ('vienna','nupack'):raise ValueError('完整试管温度曲线需要真实结构引擎；局部Tm不是该曲线。')
    cond=Conditions(celsius=c['celsius'],sodium_M=(c['na_mM']+c['k_mM'])/1000,magnesium_M=c['mg_mM']/1000,a_nM=c['a_nM'],b_nM=c['b_nM'])
    return melting_scan(c['aptamer'],r['blocker'],'DNA','DNA',cond,c['backend'])
