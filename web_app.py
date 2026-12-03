# -*- coding: utf-8 -*-
"""Local browser UI using the Python standard library. Binds ONLY to 127.0.0.1.
No Streamlit, CDN, telemetry or automatic sequence uploads. Do not expose to internet.
"""
from http.server import HTTPServer,BaseHTTPRequestHandler
from urllib.parse import urlparse
import json,threading,argparse,webbrowser
from aptcas.workflow import default_config,load_config,analyze,summary_rows,scan_selected
from aptcas.export import result_zip,report_html
from aptcas.engines import capabilities
from aptcas.small_molecule import defaults as small_defaults,screen as small_screen,salt_scan as small_salt,selected_melt as small_melt
from aptcas.small_export import report_html as small_report,bundle as small_bundle
from small_web import PAGE_SMALL

PAGE='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>AptCas 0.5 Local</title>
<style>body{font:15px system-ui;margin:0;background:#f0f4f8;color:#253849}header{background:#163d56;color:white;padding:18px 24px}header h1{margin:0;font-size:24px}.layout{display:grid;grid-template-columns:390px 1fr;gap:14px;padding:14px}aside{background:white;padding:15px;border-radius:10px;height:calc(100vh - 140px);overflow:auto}main{min-width:0}textarea,input,select,button{box-sizing:border-box;width:100%;margin:5px 0 10px;padding:8px;font:14px monospace;border:1px solid #bccbd7;border-radius:5px}button{background:#225e80;color:white;font:15px system-ui;cursor:pointer}label{font-size:13px;font-weight:600}.row{display:grid;grid-template-columns:1fr 1fr;gap:10px}iframe{width:100%;height:calc(100vh - 230px);border:1px solid #cad5df;background:white;border-radius:8px}.warn{padding:10px;background:#fff1d9;border-radius:6px}.tools{display:flex;gap:10px}.tools button{width:auto}.small{font-size:12px;color:#5c6c76}@media(max-width:950px){.layout{grid-template-columns:1fr}aside{height:auto}iframe{height:80vh}}</style>
<header><h1>AptCas 0.5 · Structure Editor</h1>Local-only / 模型与设计结构，不是实验数据 · <a href="/small" style="color:white">小分子 / Blocker筛选 →</a></header>
<div class="layout"><aside><label>Aptamer A 5′→3′</label><textarea id="aseq" rows="3"></textarea><label>已有B（留空自动互补）</label><textarea id="bseq" rows="2"></textarea>
<div class="row"><div><label>A材料</label><select id="ma"><option>DNA</option><option>RNA</option></select></div><div><label>B材料</label><select id="mb"><option>DNA</option><option>RNA</option></select></div></div>
<div class="row"><div><label>A窗口起点</label><input id="start" type="number"></div><div><label>A窗口长度</label><input id="len" type="number"></div></div>
<label>候选编辑（REF原B 5′坐标）</label><textarea id="edits" rows="9"></textarea>
<p class="small">sub:10:AA；ins:10:TT；del:10:2；replace:10:2:TTT。每行“名称 | 操作”。</p>
<label>引擎</label><select id="backend"><option>auto</option><option>vienna</option><option>none</option></select>
<div class="row"><div><label>温度°C</label><input id="temp" type="number" step="any"></div><div><label>Na (M)</label><input id="na" type="number" step="any"></div></div>
<div class="row"><div><label>Mg (M)</label><input id="mg" type="number" step="any"></div><div><label>A (nM)</label><input id="aconc" type="number" step="any"></div></div><label>B (nM)</label><input id="bconc" type="number" step="any">
<details><summary>高级：Cas / 释放 / 完整配置JSON</summary><textarea id="config" rows="22"></textarea><button onclick="applyAdvanced()">将JSON同步到上方字段</button></details>
<button id="run" onclick="run()">生成候选 / 计算结构</button><button onclick="saveConfig()">下载配置JSON</button><input type="file" id="upload" accept=".json"><p class="small">只在本机运行，不自动发送序列到外网。引擎未安装时只生成设计结构。</p></aside>
<main><div class="warn" id="status">准备中…</div><div class="tools"><button onclick="downloadResults()">下载结果ZIP</button><button onclick="showCaps()">引擎状态</button><select id="cand" style="width:160px"></select><button onclick="melt()">选中候选温度扫描</button></div><iframe id="report" title="结构报告" sandbox="allow-downloads"></iframe><pre id="melting"></pre></main></div>
<script>
let cfg=null;const el=id=>document.getElementById(id);let busy=false;
function populate(c){cfg=c;el('config').value=JSON.stringify(c,null,2);el('aseq').value=c.a_sequence;el('bseq').value=c.b_sequence;el('ma').value=c.a_material;el('mb').value=c.b_material;el('start').value=c.a_start1;el('len').value=c.binding_length;el('edits').value=c.edits;el('backend').value=c.backend;el('temp').value=c.conditions.celsius;el('na').value=c.conditions.sodium_M;el('mg').value=c.conditions.magnesium_M;el('aconc').value=c.conditions.a_nM;el('bconc').value=c.conditions.b_nM;}
function collect(){let c=JSON.parse(el('config').value);Object.assign(c,{a_sequence:el('aseq').value,b_sequence:el('bseq').value,a_material:el('ma').value,b_material:el('mb').value,a_start1:+el('start').value,binding_length:+el('len').value,edits:el('edits').value,backend:el('backend').value});Object.assign(c.conditions,{celsius:+el('temp').value,sodium_M:+el('na').value,magnesium_M:+el('mg').value,a_nM:+el('aconc').value,b_nM:+el('bconc').value});return c;}
function applyAdvanced(){try{populate(JSON.parse(el('config').value));}catch(e){alert(e.message)}}
async function post(path,data){let r=await fetch(path,{method:'POST',headers:{'Content-Type':'application/json','X-AptCasLocal':'1'},body:JSON.stringify(data)});if(!r.ok){let e=await r.json();throw Error(e.error)}return r;}
async function run(){if(busy)return;busy=true;el('run').disabled=true;el('status').textContent='计算中…';try{let c=collect();let r=await (await post('/api/analyze',c)).json();el('report').srcdoc=r.report;el('cand').replaceChildren();for(let n of r.names){let o=document.createElement('option');o.textContent=n;el('cand').appendChild(o)}el('status').textContent=r.status;cfg=c;}catch(e){el('status').textContent=e.message}finally{busy=false;el('run').disabled=false}}
function blobSave(data,name){let a=document.createElement('a');a.href=URL.createObjectURL(data);a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),2000)}
async function downloadResults(){try{let r=await post('/api/export',{});blobSave(await r.blob(),'AptCas_v04_MODEL_RESULTS.zip')}catch(e){alert(e.message)}}
function saveConfig(){try{blobSave(new Blob([JSON.stringify(collect(),null,2)],{type:'application/json'}),'config_v04.json')}catch(e){alert(e.message)}}
async function showCaps(){let r=await (await fetch('/api/capabilities')).json();alert(JSON.stringify(r,null,2))}
async function melt(){if(busy)return;busy=true;el('status').textContent='温度扫描中…';try{let r=await (await post('/api/melt',{name:el('cand').value})).json();el('melting').textContent=JSON.stringify(r,null,2);el('status').textContent='扫描完成；可导出CSV，不保证存在单一Tm。'}catch(e){el('status').textContent=e.message}finally{busy=false}}
el('upload').onchange=async e=>{try{populate(JSON.parse(await e.target.files[0].text()))}catch(x){alert(x.message)}};
fetch('/api/config').then(r=>r.json()).then(c=>{populate(c);el('status').textContent='设计拓扑 ≠ 预测结构 ≠ 实验构象。未运行引擎时能量为NA。'});
</script></html>'''

class Handler(BaseHTTPRequestHandler):
    def log_message(self,*args):pass
    def send(self,data,kind='application/json; charset=utf-8',status=200):
        if not isinstance(data,bytes):data=data.encode('utf-8')
        self.send_response(status);self.send_header('Content-Type',kind);self.send_header('Content-Length',str(len(data)));self.send_header('X-Content-Type-Options','nosniff');self.end_headers();self.wfile.write(data)
    def asjson(self,obj,status=200):self.send(json.dumps(obj,ensure_ascii=False,allow_nan=False),status=status)
    def do_GET(self):
        if self.path=='/':self.send(PAGE,'text/html; charset=utf-8')
        elif self.path=='/small':self.send(PAGE_SMALL,'text/html; charset=utf-8')
        elif self.path=='/api/small/config':self.asjson(small_defaults())
        elif self.path=='/api/config':self.asjson(default_config())
        elif self.path=='/api/capabilities':self.asjson(capabilities())
        else:self.asjson({'error':'not found'},404)
    def do_POST(self):
        try:
            expected=f'127.0.0.1:{self.server.server_port}'
            if self.headers.get('Host') not in (expected,f'localhost:{self.server.server_port}') or self.headers.get('X-AptCasLocal')!='1':
                return self.asjson({'error':'Local requests only'},403)
            origin=self.headers.get('Origin')
            if origin and urlparse(origin).netloc not in (expected,f'localhost:{self.server.server_port}'):
                return self.asjson({'error':'Origin rejected'},403)
            length=int(self.headers.get('Content-Length','0'))
            if length<1 or length>2_000_000:return self.asjson({'error':'Request length rejected'},413)
            data=json.loads(self.rfile.read(length))
            if self.path=='/api/analyze':
                r=analyze(data);self.server.result=r;self.server.melting={}
                self.asjson({'report':report_html(r),'names':[v['name'] for v in r['candidates']],
                    'status':f"{len(r['candidates'])} candidates; computed by real engine: {sum(x['thermo'] is not None for x in r['candidates'])}. Model estimates only."})
            elif self.path=='/api/small/analyze':
                r=small_screen(data);self.server.small_result=r;self.server.small_salt={};self.server.small_melts={}
                self.asjson({'report':small_report(r),'names':[v['candidate'] for v in r['candidates']], 'status':f"{len(r['candidates'])} candidates; conditional model only."})
            elif self.path.startswith('/api/small/'):
                r=self.server.small_result
                if not r:raise ValueError('先生成小分子候选。')
                name=data.get('name')
                if not any(v['candidate']==name for v in r['candidates']):raise ValueError('候选不存在')
                if self.path=='/api/small/detail':self.asjson({'report':small_report(r,name)})
                elif self.path=='/api/small/export':self.send(small_bundle(r,name,self.server.small_salt,self.server.small_melts),'application/zip')
                elif self.path=='/api/small/salt':
                    out=small_salt(r,name);self.server.small_salt[name]=out;self.asjson(out)
                elif self.path=='/api/small/melt':
                    out=small_melt(r,name);self.server.small_melts[name]=out;self.asjson(out)
                else:self.asjson({'error':'not found'},404)
            elif self.path=='/api/export':
                if not self.server.result:raise ValueError('先生成结果。')
                self.send(result_zip(self.server.result,self.server.melting),'application/zip')
            elif self.path=='/api/melt':
                if not self.server.result:raise ValueError('先生成结果。')
                name=data['name'];m=scan_selected(self.server.result,name);self.server.melting[name]=m;self.asjson(m)
            else:self.asjson({'error':'not found'},404)
        except Exception as e:self.asjson({'error':str(e)},400)

def make_server(port=8765):
    srv=HTTPServer(('127.0.0.1',port),Handler);srv.result=None;srv.melting={};srv.small_result=None;srv.small_salt={};srv.small_melts={};return srv

def main():
    p=argparse.ArgumentParser();p.add_argument('--port',type=int,default=8765);p.add_argument('--no-browser',action='store_true');args=p.parse_args()
    srv=make_server(args.port);url=f'http://127.0.0.1:{srv.server_port}/';print('AptCas local web:',url,'\nCtrl+C退出；请勿对公网开放。')
    if not args.no_browser:threading.Timer(.4,lambda:webbrowser.open(url)).start()
    try:srv.serve_forever()
    except KeyboardInterrupt:pass
    finally:srv.server_close()
if __name__=='__main__':main()
