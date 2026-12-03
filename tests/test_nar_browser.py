import base64,hashlib,io,json,threading,urllib.request,urllib.error,zipfile
from nar_browser import make_server,example
from aptcas import __version__, DISPLAY_VERSION

def test_browser_end_to_end():
 s=make_server(0);t=threading.Thread(target=s.serve_forever,daemon=True);t.start();url=f'http://127.0.0.1:{s.server_port}'
 def post(q,token=None,origin=None):
  h={'Content-Type':'application/json','X-AptCas-Token':token or s.token}
  if origin:h['Origin']=origin
  return urllib.request.urlopen(urllib.request.Request(url+'/run',json.dumps(q).encode(),h),timeout=60)
 try:
  assert DISPLAY_VERSION.encode("utf-8") in urllib.request.urlopen(url).read()
  assert json.load(urllib.request.urlopen(url+'/info'))['version']==__version__
  c=example('ATP offset');c['offset'].update(core_min=8,core_max=8,start_min=1,start_max=1)
  q={'config':c,'mode':'offset'}
  d=json.load(post(q));assert d['rows'] and d['provenance']['model_computable']==len(d['rows'])
  with zipfile.ZipFile(io.BytesIO(base64.b64decode(d['archive']))) as z:
   m=json.loads(z.read('manifest.json'));assert all(hashlib.sha256(z.read(k)).hexdigest()==v for k,v in m['sha256'].items())
  for token,origin in [('bad',None),(None,'https://foreign.invalid')]:
   try:post(q,token,origin)
   except urllib.error.HTTPError as e:assert e.code==403
   else:assert False
  c['max_generated']=5001
  try:post(q)
  except urllib.error.HTTPError as e:assert e.code==400
  else:assert False
 finally:s.shutdown();s.server_close();t.join()
