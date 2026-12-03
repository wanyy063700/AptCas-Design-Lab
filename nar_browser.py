"""English local browser client for the unchanged unified engine. Not a public web service."""
import argparse, base64, copy, json, os, secrets, webbrowser
from http.server import HTTPServer, BaseHTTPRequestHandler
from pathlib import Path
from aptcas import __version__
from aptcas.engines import capabilities
from aptcas.unified import screen
from aptcas.unified_export import bundle, summary

ROOT=Path(__file__).resolve().parent
EXAMPLES={'ATP offset':'ATP_27_offset.json','OTA offset':'OTA_1_12_2_offset.json','Thrombin offset':'TBA1_offset.json','ATP variants':'ATP_27_variants.json','ATP Vienna quick':'ATP_27_vienna_quick.json'}

def example(name):
    from importlib.resources import files
    return json.loads(files('aptcas').joinpath('public_examples',EXAMPLES[name]).read_text(encoding='utf-8'))

from importlib.resources import files
from browser_studio import StudioSession, checked

PAGE=files('aptcas').joinpath('browser.html').read_text(encoding='utf-8')

class Handler(BaseHTTPRequestHandler):
    def log_message(self,*args): pass
    def send(self,obj,status=200,kind='application/json'):
        data=(json.dumps(obj,ensure_ascii=False,allow_nan=False) if kind=='application/json' else obj).encode()
        self.send_response(status);self.send_header('Content-Type',kind+'; charset=utf-8');self.send_header('Content-Length',str(len(data)));self.send_header('Cache-Control','no-store');self.send_header('X-Content-Type-Options','nosniff');self.send_header('X-Frame-Options','DENY');self.send_header('Referrer-Policy','no-referrer');self.end_headers();self.wfile.write(data)
    def allowed(self):
        return self.headers.get('Host') in {f'127.0.0.1:{self.server.server_port}',f'localhost:{self.server.server_port}'}
    def do_GET(self):
        from urllib.parse import urlsplit,parse_qs
        if not self.allowed():return self.send({'error':'Local host only'},403)
        p=urlsplit(self.path)
        if p.path=='/':return self.send(PAGE.replace('TOKEN',self.server.token),kind='text/html')
        if p.path=='/info':return self.send(dict(version=__version__,examples=list(EXAMPLES),capabilities=capabilities()))
        if p.path=='/example':
            try:return self.send(example(parse_qs(p.query)['name'][0]))
            except (KeyError,IndexError):return self.send({'error':'Unknown example'},404)
        self.send({'error':'Not found'},404)
    def do_POST(self):
        if not self.allowed() or self.headers.get('X-AptCas-Token')!=self.server.token or self.headers.get('Origin') not in (None,'http://'+self.headers.get('Host','')):return self.send({'error':'Local request rejected'},403)
        if self.path not in ('/run','/preview','/start','/next','/state','/results','/detail','/archive','/reset','/normalize'):return self.send({'error':'Not found'},404)
        try:
            n=int(self.headers.get('Content-Length','0'))
            if not 0<n<=200000:return self.send({'error':'Request size rejected'},413)
            q=json.loads(self.rfile.read(n))
            if self.path!='/run':
                studio=self.server.studio
                if self.path=='/normalize':return self.send(checked(q['config']))
                if self.path=='/archive':
                    data,name=studio.archive(q)
                    self.send_response(200);self.send_header('Content-Type','application/zip');self.send_header('Content-Length',str(len(data)));self.send_header('Content-Disposition',f'attachment; filename="{name}"');self.send_header('Cache-Control','no-store');self.send_header('X-Content-Type-Options','nosniff');self.end_headers();self.wfile.write(data);return
                if self.path=='/reset':
                    if q.get('confirm') is not True:raise ValueError('Explicit confirmation required.')
                    return self.send(studio.reset())
                if self.path in ('/next','/state'):return self.send(getattr(studio,self.path[1:])())
                return self.send(getattr(studio,self.path[1:])(q))
            c=q['config'];mode=q['mode'];window=q.get('window') if mode=='variants' else None
            if mode not in ('offset','reference','variants'):raise ValueError('Unknown design mode')
            if len(c['aptamer'])>200 or len(c.get('target_doses',[]))>21 or not 1<=c.get('max_generated',5000)<=5000 or not 1<=c.get('max_engine_jobs',100)<=100 or c.get('export_top',1)>5:raise ValueError('Browser run limits exceeded; use CLI or desktop.')
            if c.get('backend') not in ('none','local_nn_reference','vienna'):raise ValueError('Unsupported browser backend')
            r=screen(c,mode,tuple(window) if window else None)
            z=bundle(r);self.send(dict(rows=[summary(v) for v in r['candidates']],provenance=r['provenance'],archive=base64.b64encode(z).decode('ascii')))
        except Exception as e:self.send({'error':str(e)},400)

class LocalServer(HTTPServer):
    def server_close(self):
        try:self.studio.close()
        finally:super().server_close()

def make_server(port=8765,container=False):
    s=LocalServer(('0.0.0.0' if container else '127.0.0.1',port),Handler);s.token=secrets.token_urlsafe(32);s.studio=StudioSession();return s

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--port',type=int,default=8765);p.add_argument('--no-open',action='store_true');p.add_argument('--container',action='store_true',help='Only inside a container with loopback-only published port');p.add_argument('--version',action='version',version=__version__);a=p.parse_args(argv)
    s=make_server(a.port,a.container);url=f'http://127.0.0.1:{s.server_port}';print(url,flush=True)
    if not a.no_open and not a.container:webbrowser.open(url)
    try:s.serve_forever()
    except KeyboardInterrupt:pass
    finally:s.server_close()
if __name__=='__main__':main()
