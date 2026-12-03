import json,urllib.request,urllib.error,threading,io,zipfile
from web_app import make_server
from aptcas.workflow import default_config

def test_local_web_end_to_end():
 srv=make_server(0);thread=threading.Thread(target=srv.serve_forever,daemon=True);thread.start();base=f'http://127.0.0.1:{srv.server_port}'
 def post(path,data,extra=None):
  headers={'Content-Type':'application/json','X-AptCasLocal':'1'};headers.update(extra or {})
  req=urllib.request.Request(base+path,json.dumps(data).encode(),headers=headers)
  return urllib.request.urlopen(req,timeout=20)
 try:
  assert b'AptCas 0.5' in urllib.request.urlopen(base).read()
  cfg=json.load(urllib.request.urlopen(base+'/api/config'));cfg['backend']='none'
  r=json.load(post('/api/analyze',cfg));assert len(r['names'])==6 and 'DESIGNED' in r['report']
  z=zipfile.ZipFile(io.BytesIO(post('/api/export',{}).read()));assert 'manifest.json' in z.namelist()
  try:post('/api/analyze',cfg,{'Origin':'https://evil.example'})
  except urllib.error.HTTPError as e:assert e.code==403
  else:assert False,'foreign origin was not rejected'
 finally:srv.shutdown();srv.server_close();thread.join()
