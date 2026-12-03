"""Auditable exports; no empirical observations generated."""
import io, json, html, zipfile, hashlib, platform, sys, statistics
from .export import csv_bytes, json_bytes
from .structure import analyze_structure
from .visual import svg_structure, alignment_html
from .unified import MODEL_NOTE, NN_SCOPE
from . import __version__, DISPLAY_VERSION
from .provenance import file_manifest, attach_provenance, fingerprint

FIELDS=['candidate','design_sha256','parent_candidate','parent_blocker','selected_reference_B_positions','edit_type','operation','start1','end1','core_length','reference_B','core_B','blocker','blocker_length','tail_5','tail_3','tail_5_nt','tail_3_nt','designed_wc_bp','offset_direction','offset_register_extra_wc_bp','offset_longest_wc_run_bp','offset_tail_longest_wc_run_bp','offset_note','mismatch_count','inserted_nt','deleted_nt','GC_pct','local_Tm_C','local_DeltaG_ref_kcal_mol','local_Kd_ref_nM','nn_status','ensemble_DeltaG_kcal_mol','ensemble_Kd_nM','KdB_nM','KdB_source','engine_status','blank_pct','focus_total_pct','focus_net_pp','focus_displacement_pct','input_for_total_goal','input_for_50pct_displacement','model_status','overall_status','guide_status']
def summary(r):
    return {**{k:r.get(k) for k in FIELDS},**{f'check_{k}':v for k,v in r['checks'].items()},'guide_windows':len(r['guides']),'first_guide':r['guides'][0]['guide_5to3'] if r['guides'] else None}

def draw_release(ax,r,c):
    ax.clear()
    if r['curve']:
        x=[q['input_target'] for q in r['curve']]
        for key,label,style in [('total_free_B_pct','Total free blocker (%)','o-'),('displacement_pct_of_initial_AB','Net displacement (%)','s-'),('net_release_pp','Net increase (pp)','^-')]:
            ax.plot(x,[q[key] for q in r['curve']],style,ms=4,lw=1.5,label=label)
        ax.axhline(r['blank_pct'],ls='--',color='#999999',lw=1,label='Blank free blocker (%)')
        ax.axhline(c['goal_total_pct'],ls=':',color='#b36b36',lw=1,label='Total release goal (%)')
        # Keep zero on x-axis and logarithmically space positive concentrations.
        positive=[v for v in x if v>0]
        if positive and max(positive)/min(positive)>=10:ax.set_xscale('symlog',linthresh=min(positive))
        ax.set_ylim(0,105);ax.legend(loc='best',fontsize=8,frameon=False)
    else:ax.text(.5,.5,'No applicable affinity / competition calculation',ha='center',va='center',transform=ax.transAxes);ax.set_ylim(0,100)
    ax.set_xlabel((c['target_name'] or 'Target')+' ('+c['target_unit']+', input before dilution)');ax.set_ylabel('Model fraction (%) / increase (pp)');ax.set_title(r['candidate']+' | CONDITIONAL MODEL',fontsize=10);ax.grid(alpha=.16)

def tradeoff_front(rows):
    """Non-dominated coordinates: minimize blank, maximize total release. Equal points collapsed."""
    points=sorted(set((r['blank_pct'],r['focus_total_pct']) for r in rows if r.get('blank_pct') is not None and r.get('focus_total_pct') is not None),key=lambda p:(p[0],-p[1]))
    best=-1.;out=[]
    for x,y in points:
        if y>best+1e-10:out.append((x,y));best=y
    return out

def draw_tradeoff(ax,rows,c):
    ax.clear();known=[r for r in rows if r.get('blank_pct') is not None and r.get('focus_total_pct') is not None]
    ax.set_xlim(0,100);ax.set_ylim(0,100)
    from matplotlib.patches import Rectangle
    ax.add_patch(Rectangle((0,c['goal_total_pct']),c['max_blank_pct'],100-c['goal_total_pct'],facecolor='#e2eee5',edgecolor='#739a7d',lw=.8,label='Goal region'))
    if known:
        ax.scatter([r['blank_pct'] for r in known],[r['focus_total_pct'] for r in known],s=17,alpha=.5,color='#487b9d',label='Computed candidates')
        front=tradeoff_front(known)
        ax.plot([p[0] for p in front],[p[1] for p in front],'o-',ms=3,lw=1,color='#a66b36',label='Pareto front (batch)')
    else:ax.text(.5,.5,'No applicable affinity / competition values',ha='center',va='center',transform=ax.transAxes)
    ax.axvline(c['max_blank_pct'],color='#888888',ls='--',lw=.8);ax.axhline(c['goal_total_pct'],color='#888888',ls='--',lw=.8)
    ax.set_xlabel('Blank free blocker (%)');ax.set_ylabel('Target total free blocker (%)');ax.set_title(f'Conditional model | {len(known)}/{len(rows)} computable | dose {c["focus_dose"]:g} {c["target_unit"]}',fontsize=10);ax.legend(loc='lower right',fontsize=8,frameon=False);ax.grid(alpha=.15)

def plot_svg(draw,*args):
    from matplotlib.figure import Figure
    from matplotlib import rc_context
    with rc_context({'svg.fonttype':'none','font.family':'DejaVu Sans'}):
        f=Figure(figsize=(6.8,4.6));ax=f.add_subplot(111);draw(ax,*args);f.tight_layout();b=io.BytesIO();f.savefig(b,format='svg');return b.getvalue()

def guide_svg(r,g):
    # Antiparallel pairing; both strands contain exactly the chosen window.
    a=g['spacer_5to3'];b=g['activator_target_5to3'][::-1];w=max(800,100+25*len(a));esc=html.escape
    s=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="218" viewBox="0 0 {w} 218"><rect width="100%" height="100%" fill="white"/><g font-family="Arial,sans-serif" fill="#213748"><text x="20" y="25" font-size="17">{esc(g["profile"])} | Guide sequence compatibility only</text>',f'<text x="20" y="50" font-size="13" font-family="monospace">crRNA 5′ {esc(g["guide_5to3"])} 3′</text>','<text x="18" y="91" font-size="12">5′</text><text x="18" y="142" font-size="12">3′</text>']
    for i,(x,y) in enumerate(zip(a,b)):
        p=55+i*25;s.append(f'<text x="{p}" y="91" text-anchor="middle" font-size="16" fill="#326f96">{x}</text><line x1="{p}" y1="100" x2="{p}" y2="124" stroke="#9caeb8" stroke-dasharray="3 3"/><text x="{p}" y="142" text-anchor="middle" font-size="16" fill="#af6737">{y}</text>')
    s.append(f'<text x="{55+len(a)*25}" y="91" font-size="12">3′</text><text x="{55+len(a)*25}" y="142" font-size="12">5′</text><text x="20" y="174" font-size="12">Activator window: {g["coordinate_1"]}; designed unpaired {g["designed_unpaired_nt"]}/{len(a)} nt</text><text x="20" y="197" font-size="11">Not an activity or RNP accessibility prediction.</text></g></svg>')
    return ''.join(s).encode()

def bundle(result,selected=None,scans=None,export_top=None):
    # New exports from older in-memory results receive provenance as well.
    if 'provenance' not in result:result=attach_provenance(result)
    c=result['config'];rs=result['candidates'];scans=scans or {}
    if result['provenance']['config_sha256']!=fingerprint(c):raise ValueError('Configuration differs from run snapshot; recalculate before export.')
    limit=c['export_top'] if export_top is None else export_top
    if not isinstance(limit,int) or not 1<=limit<=50:raise ValueError('export_top must be an integer 1..50.')
    chosen=next((r for r in rs if r['candidate']==selected),rs[0]);take=rs[:limit];take=take if chosen in take else take+[chosen]
    rows=[summary(r) for r in rs];seq=[dict(Name='Aptamer',Type=c['a_material'],Sequence_5to3=c['aptamer'],Length_nt=len(c['aptamer']),Status='User input; verify source')];gr=[];dose=[];motifs=[]
    files={'Project_config_v06.json':json_bytes(c),'Table_S2_Candidate_Design_and_Filter_MODEL.csv':csv_bytes(rows),'Feasibility_MODEL.json':json_bytes(result['feasibility'])}
    for r in rs:
        name=r['candidate'];seq.append(dict(Name=name,Type=c['b_material'],Sequence_5to3=r['blocker'],Length_nt=len(r['blocker']),Status='Candidate, unvalidated'))
        dose.extend(dict(candidate=name,KdB_source=r['KdB_source'],**q) for q in r['curve'])
        for i,g in enumerate(r['guides'],1):
            gr.append(dict(candidate=name,guide_index=i,**{k:v for k,v in g.items() if k!='alignment'}));seq.append(dict(Name=f'{name}_guide{i}',Type='RNA',Sequence_5to3=g['guide_5to3'],Length_nt=len(g['guide_5to3']),Status='Sequence compatible only'))
    groups=[]
    for typ in sorted(set(r['edit_type'] for r in rs)):
        sub=[r for r in rs if r['edit_type']==typ];known=[r for r in sub if r['focus_total_pct'] is not None]
        groups.append(dict(edit_type=typ,total_candidates=len(sub),release_computable=len(known),release_NA=len(sub)-len(known),model_pass=sum(r['model_status']=='PASS' for r in sub),overall_model_pass=sum(r['overall_status']=='MODEL_CRITERIA_MET_UNVALIDATED' for r in sub),median_total_pct=statistics.median(r['focus_total_pct'] for r in known) if known else None,median_net_pp=statistics.median(r['focus_net_pp'] for r in known) if known else None))
    files['Variant_Type_Summary_MODEL.csv']=csv_bytes(groups)
    files['figures/Batch_Tradeoff_MODEL.svg']=plot_svg(draw_tradeoff,rs,c)
    files.update({'Table_S1_Oligonucleotide_CANDIDATES.csv':csv_bytes(seq),'Table_S3_Release_Dose_Response_MODEL.csv':csv_bytes(dose),'Guide_Compatibility.csv':csv_bytes(gr)})
    for r in take:
        pre='figures/'+r['candidate'];materials=[c['a_material'],c['b_material']];sequences=[c['aptamer'],r['blocker']];st=analyze_structure(sequences,materials,r['designed_db'],'DESIGNED_NOT_PREDICTED');files[pre+'_Design.svg']=svg_structure(st,r['candidate']).encode();motifs.extend(dict(candidate=r['candidate'],**m) for m in st['motifs']);files[pre+'_Release_MODEL.svg']=plot_svg(draw_release,r,c)
        if r['predicted_db']:
            files[pre+'_Predicted_MFE.svg']=svg_structure(analyze_structure(sequences,materials,r['predicted_db'],'PREDICTED_MFE_NOT_EXPERIMENT'),r['candidate']+' MFE').encode()
        for k,ss,seq1,mat in [('Aptamer',r['aptamer_mfe_db'],c['aptamer'],c['a_material']),('Blocker',r['blocker_mfe_db'],r['blocker'],c['b_material'])]:
            if ss:files[pre+'_'+k+'_MFE.svg']=svg_structure(analyze_structure([seq1],[mat],ss,'PREDICTED_MFE_NOT_EXPERIMENT'),k+' MFE').encode()
        if r['guides']:files[pre+'_Guide.svg']=guide_svg(r,r['guides'][0])
        if r['thermo']:files[pre+'_Thermodynamics.json']=json_bytes(r['thermo'])
    files['Designed_Motifs_top_candidates.csv']=csv_bytes(motifs)
    for key,v in scans.items():
        if isinstance(v,dict):files['scans/'+key+'.json']=json_bytes(v);files['scans/'+key+'.csv']=csv_bytes(v.get('rows',[]))
        else:files['scans/'+key+'.csv']=csv_bytes(v)
    esc=lambda v:html.escape('NA' if v is None else f'{v:.6g}' if isinstance(v,float) else str(v))
    keys=['candidate','edit_type','start1','end1','core_length','blocker_length','tail_5_nt','tail_3_nt','offset_register_extra_wc_bp','offset_longest_wc_run_bp','KdB_nM','KdB_source','blank_pct','focus_total_pct','focus_net_pp','focus_displacement_pct','check_blank','check_total','check_net_pp','check_guide','overall_status']
    h=['<!doctype html><html lang="en"><meta charset="utf-8"><title>AptCas Unified VERSION_TOKEN Report</title><style>body{font:14px system-ui,sans-serif;max-width:1350px;margin:30px auto;padding:0 20px;color:#213748}h1,h2{color:#245b78}table{border-collapse:collapse;font-size:12px}th,td{border-bottom:1px solid #dce3e7;text-align:left;padding:6px}th{background:#edf3f6;position:sticky;top:0}pre{white-space:pre-wrap;overflow-wrap:anywhere}.scroll{overflow:auto;max-height:550px}svg{max-width:100%;height:auto}</style><h1>AptCas VERSION_TOKEN — Unified design report</h1>',f'<p>{esc(c["title"])} | {len(rs)} candidates | MODEL ONLY</p><p>{esc(MODEL_NOTE)}</p><p>{esc(NN_SCOPE)}</p><h2>Feasibility</h2><pre>{esc(json.dumps(result["feasibility"],indent=2,ensure_ascii=False))}</pre>', '<h2>Batch tradeoff (conditional model)</h2><img src="figures/Batch_Tradeoff_MODEL.svg" alt="batch tradeoff"><h2>Candidate evaluation</h2><div class="scroll"><table><tr>'+''.join('<th>'+esc(k)+'</th>' for k in keys)+'</tr>']
    for row in rows:h.append('<tr>'+''.join('<td>'+esc(row.get(k))+'</td>' for k in keys)+'</tr>')
    pre='figures/'+chosen['candidate'];h+=['</table></div><h2>Selected candidate</h2>'+esc(chosen['candidate']),alignment_html(chosen['alignment']),files[pre+'_Design.svg'].decode(),'<img src="'+pre+'_Release_MODEL.svg" alt="release model">']
    if chosen['guides']:h.append(files[pre+'_Guide.svg'].decode())
    h+=['<h2>Selected candidate record</h2><pre>'+esc(json.dumps(summary(chosen),indent=2,ensure_ascii=False))+'</pre><h2>Configuration</h2><pre>'+esc(json.dumps(c,indent=2,ensure_ascii=False))+'</pre></html>']
    h[0]=h[0].replace('VERSION_TOKEN',DISPLAY_VERSION)
    files['Calculation_Report.html']=''.join(h).encode('utf-8')
    files['Run_provenance.json']=json_bytes(result['provenance'])
    files['results_MODEL.json']=json_bytes(result)
    files['README_MODEL.txt']=(MODEL_NOTE+'\n'+NN_SCOPE+'\nNA = unavailable, not zero. All candidates and available dose points are exported. Figures are for the top N plus the selected candidate. Scans only exported after explicit calculation. No experimental data.\n').encode()
    files['manifest.json']=json_bytes(file_manifest(files,backend_availability=result['engine_availability'],config_sha256=result['provenance']['config_sha256'],export_top=limit,selected_candidate=chosen['candidate']))
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,'w',zipfile.ZIP_DEFLATED) as z:
        for k,v in files.items():z.writestr(k,v)
    return buf.getvalue()
