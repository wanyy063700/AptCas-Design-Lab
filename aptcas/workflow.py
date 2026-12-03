import copy,json,math
from dataclasses import asdict
from .sequences import (clean_sequence,revcomp,variants_from_lines,Variant,align_to_window,
    alignment_from_reference_map,alignment_to_db)
from .structure import analyze_structure,compare_structures
from .engines import Conditions,run_engine,capabilities,pick_backend,melting_scan
from .cas import guide_design,PROFILES
from .equilibrium import conditional_release,mass_balance


def default_config():
    return {'schema':'AptCas.Structure.v0.4','title':'DEMO: arbitrary sequences, not beta-CTX aptamer',
        'a_sequence':'GAGTTCACGATCGTACGCTAGCAGTACCTGAG','a_material':'DNA','b_sequence':'','b_material':'DNA',
        'a_start1':4,'binding_length':24,
        'edits':'B_bulge_2 | ins:10:TT\nA_bulge_2 | del:10:2\nInternal_2x2 | sub:10:AA\nAsymmetric_loop | replace:10:2:TTT\nTail_3 | ins:0:AAA',
        'scan_tmin_C':10.,'scan_tmax_C':85.,'scan_points':26,
        'conditions':asdict(Conditions()),'backend':'auto','calculate_structures':True,
        'specified_structures':{},'guide_enabled':True,'cas_profile':'LbCas12a','activator_source':'blocker',
        'independent_activator':'','activator_material':'DNA','activator_type':'ssDNA','reporter':'ssDNA',
        'spacer_length':20,'activator_start1':1,'guide_mode':'redesign','fixed_spacer':'','guide_template':'','fixed_target_length':None,
        'mechanism':'hybridization','protein_nM':10.,'protein_kd_nM':None,
        'measured_kdb_nM':None,'measured_kdb_candidate':'INPUT','kd_source':'',
        'enable_kinetics':False,'kon_b':None,'kon_p':None,'time_s':1800.,
        'invader_sequence':'','invader_material':'DNA','invader_nM':10.,
        'notes':'All results are conditional model outputs. No experimental performance.'}


def load_config(data):
    if data.get('schema')!='AptCas.Structure.v0.4':
        raise ValueError('本包为独立重构的0.4配置。旧版源码无法取回，不能保证旧JSON字段兼容；请复制序列并核对条件后保存为新JSON。')
    c=default_config();c.update(copy.deepcopy(data));return c


def _model_kdb(result):
    v=result['equilibrium']['concentrations_M'];a=v.get('A',0);b=v.get('B',0);ab=v.get('AB',0)
    if min(a,b,ab)<=0:return None
    k=a*b/ab*1e9
    return float(k) if math.isfinite(k) and k>0 else None


def _reaction_constants(result,label1,label2):
    v=result['equilibrium']['concentrations_M'];out=[]
    for original,new,sto in [('AA',label1*2,{label1:2}),('AB',label1+label2,{label1:1,label2:1}),('BB',label2*2,{label2:2})]:
        denom=v.get('A',0)**2 if original=='AA' else v.get('B',0)**2 if original=='BB' else v.get('A',0)*v.get('B',0)
        if denom>0 and v.get(original,0)>0:out.append((new,sto,math.log(v[original]/denom)))
    return out


def nucleic_equilibrium(a,b,ma,mb,cond,base,invader,mi,i_nM,backend):
    invader=clean_sequence(invader,mi)
    if i_nM<=0:raise ValueError('入侵链浓度必须>0。')
    # Pairwise connected dimer constants, one consistent engine and conditions.
    chosen='nupack' if base['engine']=='NUPACK' else 'vienna'
    ai=run_engine(a,invader,ma,mi,Conditions(**{**asdict(cond),'b_nM':i_nM}),chosen)
    bi=run_engine(b,invader,mb,mi,Conditions(**{**asdict(cond),'a_nM':cond.b_nM,'b_nM':i_nM}),chosen)
    reactions={r[0]:r for r in _reaction_constants(base,'A','B')}
    for r in _reaction_constants(ai,'A','I')+_reaction_constants(bi,'B','I'):reactions[r[0]]=r
    eq=mass_balance({'A':cond.a_nM*1e-9,'B':cond.b_nM*1e-9,'I':i_nM*1e-9},list(reactions.values()))
    ab0=base['equilibrium']['concentrations_M'].get('AB',0);ab=eq['concentrations_M'].get('AB',0)
    return {'model':'A B I AA BB II AB AI BI equilibrium; no trimers/branch migration/time prediction',
            'equilibrium':eq,'net_loss_of_AB_nM':(ab0-ab)*1e9,
            'AB_loss_pct':100*(ab0-ab)/ab0 if ab0>0 else None,
            'warning':'Loss of AB can include B sequestration as BI, not necessarily free functional activator.',
            'AI_structure':ai['complexes'].get('AB',{}).get('structure'),'BI_structure':bi['complexes'].get('AB',{}).get('structure')}


def analyze(config,progress=None):
    cfg=load_config(config)
    ma=str(cfg['a_material']).upper();mb=str(cfg['b_material']).upper()
    a=clean_sequence(cfg['a_sequence'],ma)
    cfg['a_material']=ma;cfg['b_material']=mb;cfg['a_sequence']=a
    if cfg['b_sequence'].strip():cfg['b_sequence']=clean_sequence(cfg['b_sequence'],mb)
    start=int(cfg['a_start1']);length=int(cfg['binding_length'])
    if start<1 or length<4 or start+length-1>len(a):raise ValueError('A结合窗口需要有效起点和长度≥4。')
    cond=Conditions(**cfg['conditions']);cond.validate()
    ref=revcomp(a[start-1:start-1+length],mb)
    variants=variants_from_lines(ref,cfg['edits'],mb)
    if cfg['b_sequence'].strip():
        b=clean_sequence(cfg['b_sequence'],mb)
        if b!=ref:variants.insert(1,Variant('INPUT',b,'user supplied',[]))
    result={'config':copy.deepcopy(cfg),'reference_B':ref,'engine_availability':capabilities(),'candidates':[],
            'disclaimer':'UNVALIDATED_MODEL_OUTPUTS; designed topology != predicted structure != measured structure'}
    # A fixed guide is explicitly derived from the reference input once, not per candidate.
    fixed=cfg['fixed_spacer']
    if cfg['guide_mode']=='fixed' and not fixed and cfg['activator_source']=='blocker' and cfg['activator_type']!='dsDNA':
        k=int(cfg['spacer_length']);s=int(cfg['activator_start1'])-1
        if len(ref)>=s+k:fixed=revcomp(ref[s:s+k],'RNA')
    for index,v in enumerate(variants):
        if progress:progress(index,len(variants),v.name)
        al=align_to_window(a,v.sequence,start,length,ma,mb) if v.name=='INPUT' else alignment_from_reference_map(a,ref,v,start,ma,mb)
        db=alignment_to_db(a,v.sequence,al)
        if v.name in cfg.get('specified_structures',{}):db=cfg['specified_structures'][v.name]
        designed=analyze_structure([a,v.sequence],[ma,mb],db,'USER_DESIGNED_TOPOLOGY_NOT_PREDICTION')
        rec={'name':v.name,'operation':v.operation,'sequence_B_5to3':v.sequence,'reference_map':v.reference_map,
             'alignment':al,'designed':designed,'predicted':None,'thermo':None,'thermo_status':'NOT_REQUESTED',
             'guides':[],'guide_error':'','release':None,'release_error':''}
        if cfg['calculate_structures']:
            try:
                therm=run_engine(a,v.sequence,ma,mb,cond,cfg['backend'],designed['db']);rec['thermo']=therm
                if therm is None:rec['thermo_status']='VISUAL_ONLY_ENGINE_NONE'
                else:
                    rec['thermo_status']='COMPUTED_BY_'+therm['engine']
                    pred=therm['complexes'].get('AB',{}).get('structure')
                    if pred:
                        rec['predicted']=analyze_structure([a,v.sequence],[ma,mb],pred,'PREDICTED_CONNECTED_MFE_NOT_EXPERIMENT')
                        rec['topology_comparison']=compare_structures(designed,rec['predicted'])
            except Exception as e:rec['thermo_status']=type(e).__name__+': '+str(e)
        if cfg['guide_enabled']:
            try:
                source=cfg['activator_source'];x=v.sequence if source=='blocker' else cfg['independent_activator']
                material=mb if source=='blocker' else cfg['activator_material']
                if source=='blocker' and cfg['activator_type']=='dsDNA':raise ValueError('释放的一条B不是dsDNA；双链对照须作为独立activator提供。')
                rec['guides']=guide_design(x,material,cfg['cas_profile'],cfg['activator_type'],cfg['reporter'],
                    int(cfg['spacer_length']),int(cfg['activator_start1']),cfg['guide_mode'],fixed,cfg['guide_template'],cfg['fixed_target_length'])
            except Exception as e:rec['guide_error']=str(e)
        try:
            if cfg['mechanism']=='protein_competition':
                kb=None;source=''
                if cfg['measured_kdb_nM'] is not None and v.name==cfg['measured_kdb_candidate']:
                    kb=float(cfg['measured_kdb_nM']);source='USER_KDB_FOR_THIS_CANDIDATE: '+cfg['kd_source']
                elif rec['thermo'] is not None:kb=_model_kdb(rec['thermo']);source='ensemble-derived effective Kd, then REDUCED 1:1 model without homodimers'
                if kb is None:raise ValueError('需要此候选的实测KdB或已成功运行的结构引擎Kd；不得套用其他变体Kd。')
                if cfg['protein_kd_nM'] is None:raise ValueError('蛋白Kd未给出；不产生效率。')
                rec['release']=conditional_release(cond.a_nM,cond.b_nM,kb,float(cfg['protein_nM']),float(cfg['protein_kd_nM']),
                    cfg['kon_b'] if cfg['enable_kinetics'] else None,cfg['kon_p'] if cfg['enable_kinetics'] else None,float(cfg['time_s']))
                rec['release']['KdB_nM']=kb;rec['release']['KdB_source']=source
                rec['release']['warning']='Reduced exclusive 1:1 model does not retain AA/BB, active aptamer fractions, ternary complexes or Cas feedback.'
            elif cfg['mechanism']=='strand_exchange':
                if rec['thermo'] is None:raise ValueError('核酸竞争终点需要真实引擎计算，不用序列比对分数代替。')
                rec['release']=nucleic_equilibrium(a,v.sequence,ma,mb,cond,rec['thermo'],cfg['invader_sequence'],cfg['invader_material'],float(cfg['invader_nM']),cfg['backend'])
            elif cfg['mechanism']!='hybridization':raise ValueError('机制名称不正确。')
        except Exception as e:rec['release_error']=str(e)
        result['candidates'].append(rec)
    if progress:progress(len(variants),len(variants),'done')
    return result


def summary_rows(result):
    rows=[]
    for r in result['candidates']:
        t=r['thermo'];ab=t['complexes'].get('AB',{}) if t else {};eq=t['equilibrium']['concentrations_M'] if t else {}
        p=r.get('predicted');release=r.get('release') or {}
        row={'Candidate':r['name'],'B_5to3':r['sequence_B_5to3'],'Operation':r['operation'],
            'Length_nt':len(r['sequence_B_5to3']),'Designed_bulges':r['designed']['counts']['bulge'],
            'Designed_internal_loops':r['designed']['counts']['internal_loop'],
            'Predicted_bulges':p['counts']['bulge'] if p else None,'Predicted_internal_loops':p['counts']['internal_loop'] if p else None,
            'Thermo_status':r['thermo_status'],'AB_MFE_kcal_mol':ab.get('MFE_kcal_mol'),
            'AB_ensemble_kcal_mol':ab.get('connected_ensemble_kcal_mol'),'association_DeltaG_kcal_mol':ab.get('association_DeltaG_kcal_mol'),
            'AB_equilibrium_nM':eq.get('AB',0)*1e9 if t else None,'Guide_count':len(r['guides']),'Guide_error':r['guide_error'],
            'Net_release_nM':release.get('net_release_nM',release.get('net_loss_of_AB_nM')),
            'Release_error':r['release_error'],'Data_Type':'MODEL_OUTPUT_NOT_EXPERIMENTAL'}
        rows.append(row)
    return rows


def scan_selected(result,name,tmin=None,tmax=None,points=None):
    cfg=result['config'];rec=next(r for r in result['candidates'] if r['name']==name)
    tmin=cfg['scan_tmin_C'] if tmin is None else tmin
    tmax=cfg['scan_tmax_C'] if tmax is None else tmax
    points=cfg['scan_points'] if points is None else points
    return melting_scan(cfg['a_sequence'],rec['sequence_B_5to3'],cfg['a_material'],cfg['b_material'],
                        Conditions(**cfg['conditions']),cfg['backend'],tmin,tmax,points)
