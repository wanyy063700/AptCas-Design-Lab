"""Reproducible small-molecule exports. Every result is a design/model, not measured data."""
import io, html, hashlib, json, zipfile, platform, sys
from . import __version__
from .export import csv_bytes, json_bytes
from .small_molecule import DISCLAIMER, NN_SCOPE, sensitivity
from .structure import analyze_structure
from .visual import svg_structure, alignment_html

FIELDS=['candidate','start1','end1','core_length','core_A','core_B','blocker','blocker_length','mismatch_count','mismatch_positions_B_core','GC_pct',
        'local_Tm_C','local_DeltaH_kcal_mol','local_DeltaS_ref_cal_mol_K','local_DeltaG_ref_kcal_mol','local_Kd_ref_nM','nn_status','nn_scope',
        'ensemble_A_MFE','ensemble_B_MFE','ensemble_DeltaG_kcal_mol','ensemble_Kd_nM','engine_status','KdB_nM','KdB_source',
        'blank_pct','focus_total_pct','focus_net_pp','focus_displacement_pct','passes_model_filter','guide_status']

def summary(result):
    out=[]
    for r in result['candidates']:
        g=r['guides'][0] if r['guides'] else {}
        out.append({**{k:r.get(k) for k in FIELDS},'guide_windows':len(r['guides']),
            'guide_spacer_5to3':g.get('spacer_5to3'),'crRNA_5to3':g.get('guide_5to3'),
            'guide_designed_unpaired_nt':g.get('designed_unpaired_nt'),'guide_designed_longest_unpaired_run':g.get('designed_longest_unpaired_run'),
            'guide_MFE_unpaired_nt':g.get('MFE_unpaired_nt')})
    return out

def fmt(x):
    return 'NA' if x is None else f'{x:.5g}' if isinstance(x,float) else str(x)

def esc(x):return html.escape(fmt(x))

def draw_curve(ax,r,c):
    ax.clear();rows=r['curve']
    if not rows:
        ax.text(.5,.5,'No model Kd available\nNo release curve computed',ha='center',va='center',transform=ax.transAxes);ax.set_axis_off();return
    ax.set_axis_on();xs=[q['input_target'] for q in rows]
    ax.plot(xs,[q['total_free_B_pct'] for q in rows],'o-',label='Total free B (%)',color='#276c99')
    ax.plot(xs,[q['net_release_pp'] for q in rows],'s-',label='Net release (percentage points)',color='#b26b35')
    ax.axhline(rows[0]['blank_free_B_pct'],color='#7f858b',ls='--',lw=1,label='Blank free B (%)')
    pos=[x for x in xs if x>0]
    if pos and max(pos)/min(pos)>20:ax.set_xscale('symlog',linthresh=min(pos),linscale=.6)
    ax.set_xlabel('Input '+c['target_name']+' ('+c['target_unit']+', before dilution)');ax.set_ylabel('Model release (%) / difference (pp)')
    ax.set_xlim(left=0);ax.set_ylim(bottom=0);ax.legend(fontsize=8,frameon=False);ax.grid(alpha=.18)
    ax.set_title(r['candidate']+' | '+('Local NN reference (Kd: Mg=0)' if r['KdB_source'].startswith('LOCAL_NN') else 'Conditional equilibrium'),fontsize=11)

def curve_svg(r,c):
    from matplotlib.figure import Figure
    from matplotlib import rc_context
    with rc_context({'svg.fonttype':'none','font.family':'DejaVu Sans'}):
        f=Figure(figsize=(6.4,4.4));ax=f.add_subplot(111);draw_curve(ax,r,c)
        f.subplots_adjust(left=.15,right=.95,bottom=.21,top=.87)
        f.text(.5,.035,'MODEL ONLY | '+('Local reference: Mg=0, no folding' if r['KdB_source'].startswith('LOCAL_NN') else 'Conditional affinity input'),ha='center',fontsize=8)
        buf=io.BytesIO();f.savefig(buf,format='svg');return buf.getvalue()

def guide_svg(c,r,g):
    # Explicit guide direction and 5'/3' alignment; no inferred Cas activity.
    target=g['activator_target_5to3'];spacer=g['spacer_5to3'];n=len(target)
    top=spacer;bottom=target[::-1];w=max(680,100+22*n)
    head=html.escape(g['guide_5to3']);seq=html.escape(r['blocker']);x0=66;step=21
    s=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} 230" width="{w}" height="230"><rect width="100%" height="100%" fill="white"/>',
       '<g font-family="Arial,sans-serif" fill="#243849"><text x="18" y="22" font-size="15" font-weight="bold">Lba Cas12a — candidate guide / activator alignment</text>',
       f'<text x="18" y="45" font-family="monospace" font-size="12">crRNA 5′ {head} 3′</text>',
       f'<text x="18" y="62" font-family="monospace" font-size="12">Blocker 5′ {seq} 3′</text>',
       '<text x="18" y="92" font-size="12">Spacer</text><text x="25" y="115" font-size="11">5′</text><text x="25" y="163" font-size="11">3′</text>']
    for i,(a,b) in enumerate(zip(top,bottom)):
        x=x0+i*step;s.append(f'<text x="{x}" y="115" font-size="16" fill="#276c99" font-family="monospace" text-anchor="middle">{a}</text><line x1="{x}" y1="122" x2="{x}" y2="146" stroke="#9aa6ae" stroke-dasharray="3 3"/><text x="{x}" y="163" font-family="monospace" font-size="16" text-anchor="middle" fill="#b26b35">{b}</text>')
    s.append(f'<text x="{x0+n*step}" y="115" font-size="11">3′</text><text x="{x0+n*step}" y="163" font-size="11">5′</text>')
    s.append(f'<text x="18" y="190" font-size="11">Target DNA · window start {g["coordinate_1"]} · designed unpaired {g["designed_unpaired_nt"]}/{n} nt</text><text x="18" y="212" font-size="11" fill="#64747f">Sequence/design only — not RNP accessibility or cleavage activity.</text></g></svg>')
    return ''.join(s).encode('utf-8')

def report_html(result,selected=None,salt=None,melts=None):
    c=result['config'];rs=result['candidates'];n=len(rs);valid=sum(x['passes_model_filter'] is True for x in rs)
    keys=['candidate','blocker','core_length','mismatch_count','local_Tm_C','local_DeltaG_ref_kcal_mol','KdB_nM','KdB_source','blank_pct','focus_total_pct','focus_net_pp','guide_status']
    h=['<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>AptCas 0.5 Small Molecule Report</title><style>body{font:14px system-ui;color:#243849;margin:25px;background:#f5f7f8}h1,h2{color:#254f6b}table{border-collapse:collapse;background:white;font-size:12px}th,td{padding:5px 8px;border-bottom:1px solid #d5dfe5;text-align:left}th{background:#e6eef3}section{padding:14px;background:white;margin:14px 0;border:1px solid #d5dfe5}pre{white-space:pre-wrap;overflow-wrap:anywhere}svg{max-width:100%;height:auto}.scroll{overflow:auto;max-height:700px}.note{color:#8c4d24}</style><h1>AptCas 0.5 · Small-Molecule Aptamer Edition</h1>',
       '<p class="note">'+esc(DISCLAIMER)+'</p><p>'+esc(NN_SCOPE)+'</p>',f'<p>Candidate count: {n} | Model-filter pass: {valid} | Focus dose: {esc(c["focus_dose"])} {esc(c["target_unit"])} (input)</p>',
       '<h2>Conditional feasibility under blank constraint</h2><pre>'+esc(json.dumps(result['feasibility'],ensure_ascii=False,indent=2))+'</pre>', '<h2>Candidate screening (not a validated ordering list)</h2><div class="scroll"><table><tr>'+''.join('<th>'+esc(k)+'</th>' for k in keys)+'</tr>']
    for r in rs:h.append('<tr>'+''.join('<td>'+esc(r.get(k))+'</td>' for k in keys)+'</tr>')
    h.append('</table></div>')
    # Draw only one or a bounded set; all numeric results exported separately.
    choose=next((r for r in rs if r['candidate']==selected),rs[0])
    for r in [choose]:
        st=analyze_structure([c['aptamer'],r['blocker']],['DNA','DNA'],r['designed_db'],'DESIGNED_TOPOLOGY_NOT_PREDICTION')
        h+=['<section><h2>'+esc(r['candidate'])+'</h2>',svg_structure(st,'Designed pairing; not experimentally validated')]
        if r['predicted_db']:
            st=analyze_structure([c['aptamer'],r['blocker']],['DNA','DNA'],r['predicted_db'],'PREDICTED_MFE_NOT_EXPERIMENT');h.append(svg_structure(st,'Predicted duplex'))
        svg=curve_svg(r,c).decode('utf-8');h.append(svg[svg.find('<svg'):])
        if r['guides']:
            g=r['guides'][0];h.append(guide_svg(c,r,g).decode('utf-8'))
        h.append('<pre>'+esc(json.dumps({k:r.get(k) for k in FIELDS},ensure_ascii=False,indent=2))+'</pre></section>')
    h.append('<h2>Configuration snapshot</h2><pre>'+esc(json.dumps(c,ensure_ascii=False,indent=2))+'</pre><p>Unused supplied Kd IDs: '+esc(result.get('unused_kdb_ids',[]))+'</p></html>')
    return ''.join(h)

def bundle(result,selected=None,salt=None,melts=None):
    c=result['config'];rs=result['candidates'];salt=salt or {};melts=melts or {}
    chosen=list(rs[:c['export_top']]);selected_r=next((r for r in rs if r['candidate']==selected),None)
    if selected_r and selected_r not in chosen:chosen.append(selected_r)
    rows=summary(result);seq=[dict(Name='Aptamer',Type='ssDNA',Sequence_5to3=c['aptamer'],Length_nt=len(c['aptamer']),Status='Input construct; verify source/ordering')];guide_rows=[];dose=[];sens=[]
    files={'SmallMolecule_config_v05.json':json_bytes(c),'Table_S2_Blocker_Thermodynamics_MODEL.csv':csv_bytes(rows),
           'Calculation_Report.html':report_html(result,selected).encode('utf-8'),'Feasibility_MODEL.json':json_bytes(result['feasibility'])}
    for r in rs:
        dose.extend(dict(candidate=r['candidate'],KdB_source=r['KdB_source'],**q) for q in r['curve'])
        seq.append(dict(Name=r['candidate'],Type='ssDNA',Sequence_5to3=r['blocker'],Length_nt=r['blocker_length'],Status='Candidate, unvalidated'))
        for i,g in enumerate(r['guides']):
            row={k:v for k,v in g.items() if k!='alignment'};row.update(candidate=r['candidate'],guide_rank=i+1);guide_rows.append(row)
            seq.append(dict(Name=r['candidate']+'_guide_'+str(i+1),Type='RNA',Sequence_5to3=g['guide_5to3'],Length_nt=len(g['guide_5to3']),Status='Sequence compatibility only, unvalidated'))
    files['Table_S1_Oligonucleotide_CANDIDATES.csv']=csv_bytes(seq)
    files['Table_S3_Blocker_Release_MODEL.csv']=csv_bytes(dose)
    files['crRNA_Sequence_Compatibility.csv']=csv_bytes(guide_rows)
    for r in chosen:
        name=r['candidate'];prefix='figures/'+name
        st=analyze_structure([c['aptamer'],r['blocker']],['DNA','DNA'],r['designed_db'],'DESIGNED_TOPOLOGY_NOT_PREDICTION')
        files[prefix+'_Designed_Duplex.svg']=svg_structure(st,name+' · Designed topology').encode('utf-8')
        if r['predicted_db']:
            st=analyze_structure([c['aptamer'],r['blocker']],['DNA','DNA'],r['predicted_db'],'PREDICTED_MFE_NOT_EXPERIMENT');files[prefix+'_Predicted_Duplex.svg']=svg_structure(st,name+' · Predicted MFE').encode('utf-8')
        for k,ss,seq1 in [('Aptamer',r['aptamer_mfe_db'],c['aptamer']),('Blocker',r['blocker_mfe_db'],r['blocker'])]:
            if ss:files[prefix+'_'+k+'_MFE.svg']=svg_structure(analyze_structure([seq1],['DNA'],ss,'PREDICTED_MFE_NOT_EXPERIMENT'),k+' MFE').encode('utf-8')
        if r['curve']:files[prefix+'_Release_MODEL.svg']=curve_svg(r,c)
        if r['guides']:files[prefix+'_crRNA_Alignment.svg']=guide_svg(c,r,r['guides'][0])
        sens.extend(sensitivity(result,name))
    files['Target_Kd_Sensitivity_MODEL.csv']=csv_bytes(sens)
    for name,s in salt.items():files['scans/'+name+'_Salt_MODEL.csv']=csv_bytes(s)
    for name,m in melts.items():
        files['scans/'+name+'_Melting_MODEL.csv']=csv_bytes(m['rows']);files['scans/'+name+'_Melting_metadata.json']=json_bytes({k:v for k,v in m.items() if k!='rows'})
        from matplotlib.figure import Figure
        from matplotlib import rc_context
        with rc_context({'svg.fonttype':'none'}):
            f=Figure(figsize=(6,4));ax=f.add_subplot(111);ax.plot([x['temperature_C'] for x in m['rows']],[x['AB_fraction_of_limiting_strand'] for x in m['rows']],'o-');ax.axhline(.5,ls='--');ax.set_xlabel('Temperature (°C)');ax.set_ylabel('AB / limiting strand');ax.set_title('MODEL T_half: '+str(m['apparent_T_half_C']));f.tight_layout();buf=io.BytesIO();f.savefig(buf,format='svg');files['scans/'+name+'_Melting_MODEL.svg']=buf.getvalue()
    files['results_MODEL.json']=json_bytes(result)
    files['READ_ME_FIRST.txt']=(DISCLAIMER+'\n'+NN_SCOPE+'\nAll candidate rows and release points are exported; figures and Kd sensitivity are exported for first '+str(c['export_top'])+' rows plus selected candidate. Salt/melt results require explicit scan. Empty CSV means no applicable calculation. NA is not zero. No actual instrument results.\n').encode('utf-8')
    files['manifest.json']=json_bytes(dict(version=__version__,python=sys.version,platform=platform.platform(),backend_availability=result['engine_availability'],sha256={k:hashlib.sha256(v).hexdigest() for k,v in files.items()}))
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,'w',zipfile.ZIP_DEFLATED) as z:
        for k,v in files.items():z.writestr(k,v)
    return buf.getvalue()
