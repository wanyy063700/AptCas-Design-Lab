"""Unified design pipeline. Conditional models, not experimental assay validation."""
from __future__ import annotations
import copy, itertools, math, re, hashlib, json
from functools import lru_cache
from .sequences import (clean_sequence, revcomp, complement, apply_edits, Variant,
    alignment_from_reference_map, alignment_to_db)
from .small_molecule import (ATP_27, ATP_KD_NOTE, SYNTHETIC_42, SYNTHETIC_47, UNIT_NM, finite, ints, unit_nM,
    competition_curve, feasibility, core_nn, NN_SCOPE, DISCLAIMER)
from .engines import Conditions, run_engine, capabilities, melting_scan
from .structure import analyze_structure, pair_table
from .cas import PROFILES, guide_design
from .provenance import attach_provenance

SCHEMA='AptCas.Unified.v0.6'
MODEL_NOTE=DISCLAIMER+' All guide results are sequence-only. Designed topology is not a predicted conformation. '

def defaults(preset=None):
    c=dict(schema=SCHEMA,title='Custom aptamer',aptamer='',a_material='DNA',b_material='DNA',target_type='small molecule',target_name='',target_unit='nM',target_kd=None,target_kd_note='',model_enabled=True,
        a_nM=100.,b_nM=100.,celsius=25.,na_mM=100.,k_mM=0.,mg_mM=0.,sample_uL=10.,recognition_uL=20.,cas_uL=100.,
        target_doses=[0,0.1,1,10,100],focus_dose=10.,start_min=1,start_max=0,length_min=8,length_max=14,
        sub_enabled=True,sub_positions='',max_substitutions=1,substitution_mode='up_to',max_consecutive_substitutions=0,ins_enabled=True,ins_positions='',ins_lengths=[1],del_enabled=True,del_positions='',del_lengths=[1],loop_enabled=False,loop_positions='',loop_a_len=2,loop_b_len=2,combined=False,manual_edits='',extension_5='',extension_3='',
        backend='local_nn_reference',allow_local_tails=False,max_generated=5000,max_engine_jobs=100,measured_kdb_rows=[],
        cas_profile='LbCas12a',spacer_length=20,guide_enabled=True,max_exposed_nt=None,
        max_blank_pct=5.,min_net_pp=0.5,goal_total_pct=50.,min_displacement_pct=0.,require_guide=True,require_full_or_measured=True,
        export_top=10,salt_sweep_mM=[100,200,300,500],target_kd_sensitivity=[],scan_tmin_C=10.,scan_tmax_C=85.,scan_points=21)
    if preset in ('ATP 27 nt','Synthetic 42 nt','Synthetic 47 nt'):
        is_atp=preset=='ATP 27 nt'
        c.update(title=preset,aptamer=ATP_27 if is_atp else SYNTHETIC_42 if '42' in preset else SYNTHETIC_47,
          target_name='ATP' if is_atp else 'Hypothetical ligand (software fixture)',target_unit='uM',target_kd=6.,
          target_kd_note=ATP_KD_NOTE if is_atp else 'Hypothetical affinity for numerical/performance testing only.',
          a_nM=150.,b_nM=100.,k_mM=0.,mg_mM=0.,sample_uL=10.,recognition_uL=20.,cas_uL=100.,target_doses=[0,1,3,6,15,30,60],focus_dose=15.,target_kd_sensitivity=[3.,6.,12.])
    return c

def nums(x,name,positive=False,integer=False,limit=151):
    if isinstance(x,str):x=re.split(r'[,;\s]+',x.strip()) if x.strip() else []
    out=sorted(set((ints(v,name,1,10) if integer else finite(v,name,0,1e9,positive)) for v in x))
    if len(out)>limit:raise ValueError(f'{name}: 最多 {limit} 项')
    return out

def optional_num(v,name,lo,hi,positive=False):
    return None if v is None or str(v).strip()=='' else finite(v,name,lo,hi,positive)

def validate(raw):
    if not isinstance(raw,dict):raise ValueError('Project config must be a JSON object.')
    if raw.get('schema',SCHEMA)!=SCHEMA:raise ValueError('请选择0.6项目JSON（旧配置可通过导入0.5转换）。')
    c=defaults();c.update(copy.deepcopy(raw));ma=c['a_material'];mb=c['b_material']
    if ma not in ('DNA','RNA'):raise ValueError('Aptamer material must be DNA or RNA.')
    for key in ('model_enabled','sub_enabled','ins_enabled','del_enabled','loop_enabled','combined','allow_local_tails','guide_enabled','require_guide','require_full_or_measured'):
        if type(c[key]) is not bool:raise ValueError(f'{key} must be a JSON boolean (true/false).')
    a=clean_sequence(c['aptamer'],ma);c['aptamer']=a;n=len(a)
    if mb not in ('DNA','RNA'):raise ValueError('Blocker材料必须为DNA/RNA')
    for k in ['extension_5','extension_3']:c[k]=clean_sequence(c[k],mb) if str(c[k]).strip() else ''
    c['start_min']=ints(c['start_min'],'起点下限',1,n);c['start_max']=ints(c['start_max'],'起点上限',0,n)
    if c['start_max'] and c['start_max']<c['start_min']:raise ValueError('起点范围错误')
    c['length_min']=ints(c['length_min'],'最短互补区',4,n);c['length_max']=ints(c['length_max'],'最长互补区',c['length_min'],n)
    for k in ['a_nM','b_nM','sample_uL','recognition_uL','cas_uL']:c[k]=finite(c[k],k,positive=True,hi=1e7)
    if not c['sample_uL']<=c['recognition_uL']<=c['cas_uL']:raise ValueError('样本体积≤识别体积≤Cas体积')
    for k,lo,hi in [('celsius',0,95),('na_mM',10,1100),('k_mM',0,1100),('mg_mM',0,200),('focus_dose',0,1e9),('max_blank_pct',0,100),('goal_total_pct',0,100),('min_net_pp',0,100),('min_displacement_pct',0,100)]:c[k]=finite(c[k],k,lo,hi)
    if c['na_mM']+c['k_mM']>1100:raise ValueError('单价盐浓度超过1.1 M')
    c['target_kd']=optional_num(c['target_kd'],'靶标Kd',0,1e9,True)
    if c['target_kd'] is not None and not str(c['target_kd_note']).strip():raise ValueError('填写靶标Kd时必须注明来源或假设。')
    if c['target_unit'] not in UNIT_NM:raise ValueError('浓度单位无效')
    if c['target_type'] not in ('small molecule','protein','nucleic acid','other'):raise ValueError('未知靶标类型')
    c['target_doses']=sorted(set([0.,c['focus_dose'],*nums(c['target_doses'],'剂量')]))
    c['target_kd_sensitivity']=nums(c['target_kd_sensitivity'],'Kd敏感性',True,limit=21)
    c['salt_sweep_mM']=nums(c['salt_sweep_mM'],'盐扫描',True,limit=21)
    for k in ('ins_lengths','del_lengths'):c[k]=nums(c[k],k,integer=True,limit=3)
    if any(x>3 for k in ('ins_lengths','del_lengths') for x in c[k]):raise ValueError('自动插入/缺失长度限1–3 nt')
    for k,lo,hi in [('max_substitutions',1,300),('max_consecutive_substitutions',0,300),('loop_a_len',1,3),('loop_b_len',1,3),('max_generated',1,20000),('max_engine_jobs',1,2000),('export_top',1,50),('scan_points',3,61)]:c[k]=ints(c[k],k,lo,hi)
    if c['substitution_mode'] not in ('up_to','exact'):raise ValueError('错配数量模式须为最多N个或恰好N个')
    for k in ('sub_positions','del_positions','loop_positions','ins_positions'):
        s=str(c[k]).strip();v=[int(q) for q in re.split(r'[,;\s]+',s) if q];
        if k!='ins_positions' and 0 in v:raise ValueError(f'{k} 坐标不能为0')
        c[k]=','.join(map(str,v))
    if c['backend'] not in ('local_nn_reference','nupack','vienna','none'):raise ValueError('未知计算引擎')
    if c['cas_profile'] not in PROFILES:raise ValueError('未知Cas配置')
    p=PROFILES[c['cas_profile']];c['spacer_length']=ints(c['spacer_length'],'spacer长度',*p['range']) if c['guide_enabled'] else ints(c['spacer_length'],'spacer长度',1,100)
    c['max_exposed_nt']=optional_num(c['max_exposed_nt'],'暴露上限',0,100)
    c['scan_tmin_C']=finite(c['scan_tmin_C'],'温度起点',0,95);c['scan_tmax_C']=finite(c['scan_tmax_C'],'温度终点',0,95)
    if c['scan_tmin_C']>=c['scan_tmax_C']:raise ValueError('温度扫描范围错误')
    if not isinstance(c['measured_kdb_rows'],list):raise ValueError('KdB表必须为列表')
    seen=[]
    for q in c['measured_kdb_rows']:
        if not isinstance(q,dict) or not {'aptamer','blocker','conditions','KdB_nM','source'}<=q.keys() or not isinstance(q['conditions'],dict):
            raise ValueError('Invalid KdB record: sequence, conditions, value and source are required.')
        if not isinstance(q['source'],str) or not q['source'].strip():raise ValueError('KdB record requires a nonempty source.')
        finite(q['KdB_nM'],'KdB',positive=True)
        if q.get('kind') not in (None,'measured','assumed'):raise ValueError('KdB kind must be measured or assumed.')
        identity=(q['aptamer'],q['blocker'],q['conditions'])
        if identity in seen:raise ValueError('Duplicate KdB records for the same sequences and conditions; resolve explicitly.')
        seen.append(identity)
    return c

def migrate_v05(old):
    if old.get('schema')!='AptCas.SmallMolecule.v0.5':raise ValueError('只支持0.5小分子JSON导入；旧结构项目仍可用旧版编辑器。')
    c=defaults();keys=set(c)&set(old)-{'schema','measured_kdb_rows'}
    for k in keys:c[k]=copy.deepcopy(old[k])
    c['sub_positions']=old.get('mismatch_positions','');c['max_substitutions']=max(1,int(old.get('max_mismatches',0)));c['sub_enabled']=bool(old.get('max_mismatches',0));c['ins_enabled']=False;c['del_enabled']=False
    return validate(c)

def positions(raw,n,gaps=False,internal=False):
    """B original 5' coordinates. For insertion, after position p; -1 = after final base."""
    rr=[int(x) for x in raw.split(',') if x.strip()] if raw else []
    if not rr:return list(range(1,n)) if gaps else list(range(1,n+1))
    v=sorted(set(x if x>=0 else n+1+x for x in rr));lo=0 if gaps else 1
    return [x for x in v if lo<=x<=n]

def single_edits(ref,c):
    n=len(ref);letters='ACGT' if c['b_material']=='DNA' else 'ACGU'
    if c['sub_enabled']:
        for p in positions(c['sub_positions'],n):
            for b in letters:
                if b!=ref[p-1]:yield ('Mismatch',f'sub:{p}:{b}',{p},None)
    if c['ins_enabled']:
        for p in positions(c['ins_positions'],n,gaps=True):
            for length in c['ins_lengths']:
                for s in itertools.product(letters,repeat=length):yield ('Insertion' if 0<p<n else 'Terminal insertion',f'ins:{p}:{"".join(s)}',set(),p)
    if c['del_enabled']:
        for p in positions(c['del_positions'],n):
            for length in c['del_lengths']:
                if p+length-1<=n and length<n:
                    yield ('Deletion' if 1<p and p+length-1<n else 'Terminal deletion',f'del:{p}:{length}',set(range(p,p+length)),None)
    if c['loop_enabled']:
        la,lb=c['loop_a_len'],c['loop_b_len']
        # Only internally flanked replacements. Same-length: all positions non-WC vs reference;
        # unequal length: all inserted words. Alignment is a specified loop hypothesis.
        for p in positions(c['loop_positions'],n):
            if p<=1 or p+la-1>=n:continue
            seqs=itertools.product(*[[b for b in letters if b!=ref[i]] for i in range(p-1,p-1+la)]) if la==lb else itertools.product(letters,repeat=lb)
            for ss in seqs:yield ('Internal loop design',f'replace:{p}:{la}:{"".join(ss)}',set(range(p,p+la)),p-1)

def substitution_context(ref,c,available=None,existing=()):
    """Substitutions use original B coordinates; new positions cannot overwrite old edits."""
    chosen=set(positions(c['sub_positions'],len(ref))) if available is None else set(available)
    old=set(existing);chosen-=old
    n=len(ref);cap=c['max_consecutive_substitutions'] or n
    if not c['sub_enabled']:chosen=set()
    maxk=min(c['max_substitutions'],len(chosen))
    ks=range(1,maxk+1) if c['substitution_mode']=='up_to' else ([c['max_substitutions']] if c['max_substitutions']<=maxk else [])
    return sorted(chosen),old,cap,ks

def substitution_count(ref,c,available=None,existing=()):
    """Exact combinatorial count, without materializing sequences. Counts new edits only."""
    avail,old,cap,ks=substitution_context(ref,c,available,existing)
    if not ks:return 0
    maxk=max(ks);avail=set(avail)
    if cap>=len(ref):return sum(math.comb(len(avail),k)*3**k for k in ks)
    # Count choices of positions (then multiply by three base substitutions per new position).
    states={(0,0):1}
    for p in range(1,len(ref)+1):
        nxt={}
        def add(key,v):nxt[key]=nxt.get(key,0)+v
        for (k,run),v in states.items():
            if p not in old:add((k,0),v)
            if p in old and run<cap:add((k,run+1),v)
            elif p in avail and k<maxk and run<cap:add((k+1,run+1),v)
        states=nxt
        if not states:return 0
    wanted=set(ks)
    return sum(v*3**k for (k,_),v in states.items() if k in wanted)

def substitution_groups(ref,c,available=None,existing=()):
    """Lazy, deterministic substitution enumeration; no list of the whole design space."""
    avail,old,cap,ks=substitution_context(ref,c,available,existing)
    if not ks or not substitution_count(ref,c,avail,old):return
    letters='ACGT' if c['b_material']=='DNA' else 'ACGU'
    n=len(ref);pool=set(avail)
    @lru_cache(maxsize=None)
    def feasible(p,k,run):
        if k<0 or k>n-p+1:return False
        if p>n:return k==0
        if p in old:return run<cap and feasible(p+1,k,run+1)
        return (p in pool and k>0 and run<cap and feasible(p+1,k-1,run+1)) or feasible(p+1,k,0)
    def sites(p,k,run,path):
        if p>n:
            if k==0:yield tuple(path)
            return
        if p in old:
            if run<cap and feasible(p+1,k,run+1):yield from sites(p+1,k,run+1,path)
            return
        if p in pool and k and run<cap and feasible(p+1,k-1,run+1):
            path.append(p);yield from sites(p+1,k-1,run+1,path);path.pop()
        if feasible(p+1,k,0):yield from sites(p+1,k,0,path)
    for k in ks:
        choices=itertools.combinations(avail,k) if cap>=n else sites(1,k,0,[])
        for ps in choices:
            for bases in itertools.product(*[[b for b in letters if b!=ref[p-1]] for p in ps]):
                kind='Mismatch' if k==1 else 'Double mismatch' if k==2 else 'Multiple mismatch'
                yield kind,';'.join(f'sub:{p}:{b}' for p,b in zip(ps,bases)),set(ps),None

def non_sub_edits(ref,c):
    return single_edits(ref,{**c,'sub_enabled':False})

def compatible_edits(x,y):
    t,_,covered,gap=x;u,_,cov2,gap2=y
    if t==u or 'Internal loop' in t or 'Internal loop' in u:return False
    if covered&cov2 or gap is not None and gap==gap2:return False
    if (gap is not None and (gap in cov2 or gap+1 in cov2)) or (gap2 is not None and (gap2 in covered or gap2+1 in covered)):return False
    return True

def edit_specs(ref,c,mode,available=None,existing=(),others=None):
    yield ('Reference','')
    if mode=='reference':return
    other=list(non_sub_edits(ref,c)) if others is None else others
    manual=set(line.split('|',1)[-1].strip() for line in str(c['manual_edits']).splitlines() if line.strip() and not line.lstrip().startswith('#'))-{'','reference'}
    def emit(kind,spec):
        manual.discard(spec)
        return kind,spec
    for t,s,_,_ in other:yield emit(t,s)
    for x in substitution_groups(ref,c,available,existing):
        t,s,_,_=x
        yield emit(t,s)
        if c['combined']:
            for y in other:
                if compatible_edits(x,y):yield emit('Combined',s+';'+y[1])
    if c['combined']:
        for x,y in itertools.combinations(other,2):
            if compatible_edits(x,y):yield emit('Combined',x[1]+';'+y[1])
    for spec in sorted(manual):yield 'Manual',spec

def build_design(c,start,l,kind,spec):
    a=c['aptamer'];mb=c['b_material'];e5=c['extension_5'];e3=c['extension_3']
    if not 1<=start<=len(a) or not 4<=l<=len(a)-start+1:raise ValueError('参考窗口超出适配体')
    ref=revcomp(a[start-1:start-1+l],mb)
    v=apply_edits(ref,spec,mb) if spec else Variant('REF',ref,'reference',list(range(l)))
    b=e5+v.sequence+e3
    if len(b)>300:raise ValueError('完整Blocker超过300 nt')
    # Preserve exact original B reference coordinates; tails are exterior.
    al=alignment_from_reference_map(a,ref,v,start,c['a_material'],mb)
    for col in al['columns']:
        if col['bi'] is not None:col['bi']+=len(e5)
    tail=lambda j:dict(ai=None,bi=j,a='-',b=b[j],kind='gap_A')
    al['columns']=[tail(j) for j in range(len(b)-1,len(e5)+len(v.sequence)-1,-1)]+al['columns']+[tail(j) for j in range(len(e5)-1,-1,-1)]
    # Explicit designed loop replacement: deleted and inserted positions are not forced into pairs.
    db=alignment_to_db(a,b,al)
    mismatch=sum(q['kind']=='mismatch' for q in al['columns'])
    suffix='REF' if not spec else hashlib.sha256(spec.encode()).hexdigest()[:12]
    return dict(candidate=f'W{start:03d}_L{l:02d}_{suffix}',start1=start,end1=start+l-1,core_length=l,
        reference_B=ref,core_A=a[start-1:start-1+l],core_B=v.sequence,blocker=b,blocker_length=len(b),edit_type=kind,operation=spec or 'reference',
        tail_5=e5,tail_3=e3,tail_5_nt=len(e5),tail_3_nt=len(e3),designed_wc_bp=sum(q['kind']=='WC' for q in al['columns']),
        mismatch_count=mismatch,inserted_nt=sum(x is None for x in v.reference_map),deleted_nt=l-len({x for x in v.reference_map if x is not None}),
        GC_pct=100*sum(b.count(x) for x in 'GC')/len(b),alignment=al,designed_db=db)

def iter_designs(c,mode='reference',window=None):
    if mode=='offset':
        from .offset import iter_offset
        yield from iter_offset(c,window)
        return
    if mode not in ('reference','variants'):raise ValueError('未知筛选阶段')
    a=c['aptamer'];mb=c['b_material']
    windows=[tuple(window)] if window else ((s,l) for s in range(c['start_min'],(c['start_max'] or len(a))+1) for l in range(c['length_min'],c['length_max']+1) if s+l-1<=len(a))
    if mode=='variants' and not window and str(c['manual_edits']).strip():raise ValueError('手动编辑请先选定单一参考窗口。')
    for start,l in windows:
        if not 1<=start<=len(a) or not 4<=l<=len(a)-start+1:raise ValueError('参考窗口超出适配体')
        ref=revcomp(a[start-1:start-1+l],mb)
        for kind,spec in edit_specs(ref,c,mode):
            yield build_design(c,start,l,kind,spec)

def enumerate_designs(c,mode='reference',window=None):
    out=[]
    for r in iter_designs(c,mode,window):
        out.append(r)
        if len(out)>c['max_generated']:raise ValueError(f'候选超过 {c["max_generated"]} 条；请缩小窗口、编辑长度或位点。没有静默截断。')
    if not out:raise ValueError('没有合法参考窗口')
    return out

def cond_for(c):return Conditions(celsius=c['celsius'],sodium_M=(c['na_mM']+c['k_mM'])/1000,magnesium_M=c['mg_mM']/1000,a_nM=c['a_nM'],b_nM=c['b_nM'],allow_reference=c['backend']=='vienna')

def condition_key(c):return {k:c[k] for k in ('a_material','b_material','celsius','na_mM','k_mM','mg_mM','a_nM','b_nM')}

def kd_record(c,r,kd,source):
    if not str(source).strip():raise ValueError('必须提供KdB来源（实测/假设）')
    return dict(aptamer=c['aptamer'],blocker=r['blocker'],conditions=condition_key(c),KdB_nM=finite(kd,'KdB',positive=True),source=source)

def guides(c,r):
    if not c['guide_enabled']:return [],'NOT_REQUESTED'
    p=PROFILES[c['cas_profile']];mt=c['b_material'];typ='ssDNA' if mt=='DNA' else 'ssRNA';k=c['spacer_length'];b=r['blocker'];a_len=len(c['aptamer'])
    if typ not in p['inputs']:return [],'INCOMPATIBLE_MATERIAL'
    if len(b)<k:return [],'NO_FULL_SPACER_WINDOW'
    pt=pair_table(r['designed_db']);pred=pair_table(r['predicted_db']) if r.get('predicted_db') else None;out=[]
    for i in range(len(b)-k+1):
        g=guide_design(b,mt,c['cas_profile'],typ,p['reporter'],k,i+1)[0]
        mask=[pt[a_len+j]<0 for j in range(i,i+k)];g.update(designed_unpaired_nt=sum(mask),designed_longest_unpaired_run=max(map(len,''.join('1' if q else '0' for q in mask).split('0'))),
          MFE_unpaired_nt=sum(pred[a_len+j]<0 for j in range(i,i+k)) if pred else None,exposure_warning='Topology-only; not a Cas activation or background prediction.')
        out.append(g)
    return sorted(out,key=lambda g:(g['designed_unpaired_nt'],g['designed_longest_unpaired_run'],g['coordinate_1'])),'SEQUENCE_ONLY'

def criteria(c,r):
    def test(v,threshold,upper=False):return 'NA' if v is None else 'PASS' if (v<=threshold+1e-10 if upper else v>=threshold-1e-10) else 'FAIL'
    checks={'blank':test(r.get('blank_pct'),c['max_blank_pct'],True),'total':test(r.get('focus_total_pct'),c['goal_total_pct']),
      'net_pp':test(r.get('focus_net_pp'),c['min_net_pp']),'displacement':test(r.get('focus_displacement_pct'),c['min_displacement_pct']),
      'guide':'PASS' if r['guides'] else 'FAIL' if c['guide_enabled'] else 'NA',
      'affinity_evidence':'PASS' if (r['KdB_source'].startswith('ENSEMBLE_') and 'MG0_REFERENCE' not in r['KdB_source']) or r['KdB_source'].startswith('USER_SUPPLIED_MEASURED:') else 'NA',
      'exposure':test(r['guides'][0]['designed_unpaired_nt'] if r['guides'] else None,c['max_exposed_nt'],True) if c['max_exposed_nt'] is not None else 'NOT_REQUIRED'}
    model_checks=[checks[x] for x in ('blank','total','net_pp','displacement')]
    def overall(vals):return 'FAIL' if 'FAIL' in vals else 'NA' if 'NA' in vals else 'PASS'
    model=overall(model_checks);allchecks=model_checks+([checks['guide']] if c['require_guide'] else [])+([checks['affinity_evidence']] if c['require_full_or_measured'] else [])+([checks['exposure']] if c['max_exposed_nt'] is not None else [])
    complete=overall(allchecks)
    return checks,model,{'PASS':'MODEL_CRITERIA_MET_UNVALIDATED','FAIL':'NOT_MET','NA':'NEEDS_CALCULATION'}[complete]

def dose_for_fraction(c,kb,f,f0):
    """Analytic inverse of finite-target exclusive equilibrium (input dose)."""
    if f<=f0:return 0.
    if f>=1:return None
    a,b=c['a_nM'],c['b_nM'];ab=b*(1-f);af=kb*ab/(b*f);al=a-af-ab
    if af<=0 or al<0:return None
    value=(al+unit_nM(c['target_kd'],c['target_unit'])*al/af)/UNIT_NM[c['target_unit']]*c['recognition_uL']/c['sample_uL']
    return value if math.isfinite(value) else None

def evaluate(c,rec):
    r=copy.deepcopy(rec);r.update(local_Tm_C=None,local_DeltaG_ref_kcal_mol=None,local_Kd_ref_nM=None,nn_status='NA: local DNA model not applicable',nn_scope=NN_SCOPE,
      engine_status='NOT_REQUESTED',thermo=None,predicted_db=None,aptamer_mfe_db=None,blocker_mfe_db=None,ensemble_DeltaG_kcal_mol=None,ensemble_Kd_nM=None,KdB_nM=None,KdB_source='NA',curve=[],blank_pct=None,focus_total_pct=None,focus_net_pp=None,focus_displacement_pct=None)
    if c['a_material']==c['b_material']=='DNA' and len(r['core_A'])==len(r['core_B']) and not r['inserted_nt'] and not r['deleted_nt']:
        r.update(core_nn(r['core_A'],r['core_B'],c))
    if c['backend']=='local_nn_reference':
        r['engine_status']='LOCAL_REFERENCE_ONLY'
        if r['local_Kd_ref_nM'] is not None and (r['blocker']==r['core_B'] or c['allow_local_tails']):
            r['KdB_nM']=r['local_Kd_ref_nM'];r['KdB_source']='LOCAL_NN_Mg0_NO_FOLDING'+('_TAILS_IGNORED' if r['blocker']!=r['core_B'] else '')
    elif c['backend'] in ('vienna','nupack'):
        try:
            t=run_engine(c['aptamer'],r['blocker'],c['a_material'],c['b_material'],cond_for(c),c['backend'],r['designed_db']);r['thermo']=t;r['engine_status']='COMPUTED '+t['engine']+' '+t['version'];ab=t['complexes'].get('AB',{});eq=t['equilibrium']['concentrations_M'];r.update(predicted_db=ab.get('structure'),ensemble_DeltaG_kcal_mol=ab.get('association_DeltaG_kcal_mol'),aptamer_mfe_db=t['monomers'].get('A',{}).get('structure'),blocker_mfe_db=t['monomers'].get('B',{}).get('structure'))
            if min(eq.get('A',0),eq.get('B',0),eq.get('AB',0))>0:
                kb=eq['A']*eq['B']/eq['AB']*1e9
                if math.isfinite(kb) and kb>0:
                    omitted=t['conditions_requested']['magnesium_M']!=t['conditions_effective']['magnesium_M']
                    r.update(ensemble_Kd_nM=kb,KdB_nM=kb,KdB_source='ENSEMBLE_'+t['engine']+('_MG0_REFERENCE' if omitted else '')+'_REDUCED_MODEL')
                    if omitted:r['engine_status']+=' · Mg=0参考计算（实际输入Mg保留）'
        except Exception as e:r['engine_status']='NA: '+type(e).__name__+': '+str(e)
    for q in c['measured_kdb_rows']:
        if q.get('aptamer')==c['aptamer'] and q.get('blocker')==r['blocker'] and q.get('conditions')==condition_key(c):
            source=str(q.get('source','')).strip()
            if not source:raise ValueError('KdB记录缺少来源')
            r.update(KdB_nM=finite(q['KdB_nM'],'KdB',positive=True),KdB_source=('USER_SUPPLIED_MEASURED:' if q.get('kind')=='measured' else 'USER_SUPPLIED_ASSUMED:')+source)
    if c['model_enabled'] and c['target_kd'] is not None and r['KdB_nM'] is not None:
        r['curve']=competition_curve(c['a_nM'],c['b_nM'],r['KdB_nM'],c['target_kd'],c['target_doses'],c['target_unit'],c['sample_uL'],c['recognition_uL'],c['cas_uL'])
        q=next(q for q in r['curve'] if q['input_target']==c['focus_dose']);r.update(blank_pct=q['blank_free_B_pct'],focus_total_pct=q['total_free_B_pct'],focus_net_pp=q['net_release_pp'],focus_displacement_pct=q['displacement_pct_of_initial_AB'])
    r['input_for_total_goal']=None;r['input_for_50pct_displacement']=None
    if r['curve']:
        f0=r['blank_pct']/100
        r['input_for_total_goal']=dose_for_fraction(c,r['KdB_nM'],c['goal_total_pct']/100,f0)
        r['input_for_50pct_displacement']=dose_for_fraction(c,r['KdB_nM'],f0+.5*(1-f0),f0)
    r['guides'],r['guide_status']=guides(c,r)
    r['checks'],r['model_status'],r['overall_status']=criteria(c,r)
    return r

def screen(raw,mode='reference',window=None,progress=None):
    c=validate(raw)
    if mode=='offset':
        from .offset import validate_offset
        c['offset']=validate_offset(c)
    base=enumerate_designs(c,mode,window)
    if c['backend'] in ('nupack','vienna'):
        if not capabilities()[c['backend']]['installed']:raise ValueError('Selected engine unavailable: '+capabilities()[c['backend']]['error'])
        if len(base)>c['max_engine_jobs']:raise ValueError('超过完整引擎调用上限；请先缩小参考窗口或选择候选。')
    rows=[]
    for i,r in enumerate(base):
        if progress and (i%10==0 or i==len(base)-1):progress(i,len(base),r['candidate'])
        rows.append(evaluate(c,r))
    # Ranking is triage, not quality validation: full pass first, then background-constrained net signal.
    rows.sort(key=lambda r:(r['overall_status']!='MODEL_CRITERIA_MET_UNVALIDATED',r['checks']['blank']!='PASS',r['focus_net_pp'] is None,-(r['focus_net_pp'] or 0),r['candidate']))
    f=feasibility(c) if c['model_enabled'] and c['target_kd'] is not None else None
    return attach_provenance(dict(config=c,mode=mode,window=window,candidates=rows,feasibility=f,engine_availability=capabilities(),disclaimer=MODEL_NOTE))

def selected_scans(result,name,kind):
    c=result['config'];r=next(r for r in result['candidates'] if r['candidate']==name)
    if kind=='temperature':
        if c['backend'] not in ('vienna','nupack'):raise ValueError('完整温度扫描需要实际结构引擎；局部Tm不是试管熔解曲线。')
        return melting_scan(c['aptamer'],r['blocker'],c['a_material'],c['b_material'],cond_for(c),c['backend'],c['scan_tmin_C'],c['scan_tmax_C'],c['scan_points'])
    out=[]
    vals=c['salt_sweep_mM'] if kind=='salt' else c['target_kd_sensitivity']
    for v in vals:
        cc=copy.deepcopy(c);cc['na_mM' if kind=='salt' else 'target_kd']=v;cc=validate(cc)
        if kind=='salt':cc['measured_kdb_rows']=[] # never transfer measured Kd to changed salt
        q=evaluate(cc,r);out.append(dict(value=v,kind=kind,KdB_nM=q['KdB_nM'],source=q['KdB_source'],blank_pct=q['blank_pct'],total_pct=q['focus_total_pct'],net_pp=q['focus_net_pp'],displacement_pct=q['focus_displacement_pct'],status=q['engine_status']))
    return out
