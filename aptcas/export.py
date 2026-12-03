import io,zipfile,json,csv,html,platform,sys,hashlib
from .visual import svg_structure,alignment_html,json_html
from .workflow import summary_rows
from . import __version__


def json_bytes(obj):return json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False).encode('utf-8')


def csv_bytes(rows):
    if not rows:return b''
    columns=list(dict.fromkeys(k for r in rows for k in r));out=io.StringIO(newline='')
    w=csv.DictWriter(out,fieldnames=columns);w.writeheader()
    for r in rows:
        clean={}
        for k,v in r.items():
            if isinstance(v,(dict,list)):v=json.dumps(v,ensure_ascii=False)
            # Guard spreadsheet formula execution for user-provided strings only.
            if isinstance(v,str) and v[:1] in ('=','+','-','@'):v="'"+v
            clean[k]=v
        w.writerow(clean)
    return out.getvalue().encode('utf-8-sig')


def report_html(result):
    h=['<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><title>AptCas 0.5 Structure Report</title>',
       '<style>body{font:15px system-ui,sans-serif;margin:30px;color:#263341;background:#f3f6fa}h1{margin-bottom:8px}h2{color:#225b78}section{background:white;border:1px solid #d2dbe2;border-radius:10px;margin:20px 0;padding:18px}.warn{background:#fff4e2;padding:12px;border-left:4px solid #bf7200}.muted{color:#697581;font-size:13px}.alignment{font-size:17px;letter-spacing:1px;overflow:auto}pre{white-space:pre-wrap;word-break:break-word}svg{max-width:100%;height:auto}table{border-collapse:collapse;font-size:13px}td,th{border:1px solid #d9e1e8;padding:6px;text-align:left}.scroller{overflow:auto}.pair{display:grid;grid-template-columns:repeat(auto-fit,minmax(420px,1fr));gap:10px}</style></head><body>',
       '<h1>AptCas Design Lab 0.5 · Structure Editor</h1>',
       '<p class="warn">模型输出，不是实验验证。设计结构 ≠ 最低自由能预测结构 ≠ 实测构象。未运行引擎时不填充热力学结果。\n局部配对、完整结构能量、结合集合自由能和Cas活性不可互相替代。</p>',
       '<p>'+html.escape(result['config']['title'])+'</p>']
    rows=summary_rows(result)
    if rows:
        keys=['Candidate','Length_nt','Designed_bulges','Designed_internal_loops','Predicted_bulges','AB_MFE_kcal_mol','AB_equilibrium_nM','Thermo_status']
        h+=['<div class="scroller"><table><tr>'+''.join('<th>'+k+'</th>' for k in keys)+'</tr>']
        for r in rows:h+=['<tr>'+''.join('<td>'+html.escape(str(r.get(k) if r.get(k) is not None else 'NA'))+'</td>' for k in keys)+'</tr>']
        h+=['</table></div>']
    for r in result['candidates']:
        h+=['<section><h2>'+html.escape(r['name'])+'</h2><p>B 5′→3′: <code>'+r['sequence_B_5to3']+'</code></p>',alignment_html(r['alignment']),'<div class="pair"><div>',
            svg_structure(r['designed'],'Designed topology (not prediction)'),'</div><div>']
        if r['predicted']:h.append(svg_structure(r['predicted'],'Predicted connected MFE'))
        else:h.append('<p class="warn">无预测结构：'+html.escape(r['thermo_status'])+'</p>')
        h+=['</div></div><details><summary>设计结构单元 / motifs</summary>'+json_html(r['designed']['motifs'])+'</details>']
        if r['thermo']:
            t=r['thermo'];h+=['<details><summary>热力学条件、集合和浓度</summary>'+json_html({k:v for k,v in t.items() if k!='pair_probabilities'})+'</details>']
        for i,g in enumerate(r['guides'][:5]):
            h+=['<h3>Guide–Activator '+str(i+1)+'（不是Cas活性预测）</h3><p>spacer 5′→3′: '+g['spacer_5to3']+'</p>',alignment_html(g['alignment'])]
        if r['guide_error']:h+=['<p class="warn">Cas兼容性：'+html.escape(r['guide_error'])+'</p>']
        if r['release']:h+=['<details><summary>条件性释放 / 注意模型范围</summary>'+json_html(r['release'])+'</details>']
        if r['release_error']:h+=['<p class="warn">释放未计算：'+html.escape(r['release_error'])+'</p>']
        h+=['</section>']
    h+=['<details><summary>成功计算使用的配置快照</summary>'+json_html(result['config'])+'</details></body></html>']
    return ''.join(h)


def result_zip(result,melting=None):
    files={'config_v04.json':json_bytes(result['config']),'results_MODEL_OUTPUT.json':json_bytes(result),
           'candidates_MODEL_OUTPUT.csv':csv_bytes(summary_rows(result)),
           'RED_BULGE_STRUCTURE_REPORT.html':report_html(result).encode('utf-8')}
    fasta=['>A_APTAMER_UNVALIDATED',result['config']['a_sequence']]
    for r in result['candidates']:
        name=r['name'];prefix=f'candidates/{name}'
        files[prefix+'_DESIGNED.svg']=svg_structure(r['designed'],'Designed topology: '+name).encode('utf-8')
        files[prefix+'_DESIGNED_motifs.csv']=csv_bytes(r['designed']['motifs'])
        if r['predicted']:
            files[prefix+'_PREDICTED.svg']=svg_structure(r['predicted'],'Connected MFE: '+name).encode('utf-8')
            files[prefix+'_PREDICTED_motifs.csv']=csv_bytes(r['predicted']['motifs'])
        if r['thermo']:
            files[prefix+'_pairs_WITH_SCOPE.csv']=csv_bytes([{**p,'scope':r['thermo']['pair_probability_scope']} for p in r['thermo']['pair_probabilities']])
        if r['release'] and r['release'].get('time_rows'):files[prefix+'_kinetics_CONDITIONAL.csv']=csv_bytes(r['release']['time_rows'])
        fasta += [f'>{name}_BLOCKER_UNVALIDATED',r['sequence_B_5to3']]
        for i,g in enumerate(r['guides']):fasta += [f'>{name}_guide_{i+1}_UNVALIDATED',g['guide_5to3']]
    files['sequences_UNVALIDATED.fasta']=('\n'.join(fasta)+'\n').encode('utf-8')
    if melting:
        for name,m in melting.items():
            files[f'melting/{name}_MODEL.csv']=csv_bytes(m['rows']);files[f'melting/{name}_definition.json']=json_bytes({k:v for k,v in m.items() if k!='rows'})
    manifest={'version':__version__,'python':sys.version,'platform':platform.platform(),
              'backend_availability':result['engine_availability'],
              'sha256':{k:hashlib.sha256(v).hexdigest() for k,v in files.items()}}
    files['manifest.json']=json_bytes(manifest)
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,'w',zipfile.ZIP_DEFLATED) as z:
        for k,v in files.items():z.writestr(k,v)
    return buf.getvalue()
