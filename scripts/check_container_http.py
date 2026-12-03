"""Verify running local AptCas service, including real engine and ZIP hashes."""
import argparse,base64,hashlib,io,json,re,time,urllib.request,urllib.parse,zipfile
p=argparse.ArgumentParser();p.add_argument('--url',default='http://127.0.0.1:8765');p.add_argument('--local-only',action='store_true');a=p.parse_args()
base=a.url.rstrip('/')
if urllib.parse.urlsplit(base).hostname not in ('127.0.0.1','localhost'):raise SystemExit('Use a loopback address only')
def get(path):
    with urllib.request.urlopen(base+path,timeout=20) as r:return r.read()
for i in range(30):
    try:info=json.loads(get('/info'));break
    except OSError:
        if i==29:raise
        time.sleep(2)
assert info['version']=='1.0.0rc5',info
page=get('/').decode('utf-8');token=re.search(r"token='([^']+)'",page).group(1)
name='ATP offset' if a.local_only else 'ATP Vienna quick'
if not a.local_only:assert info['capabilities']['vienna']['installed'] and info['capabilities']['vienna']['version']=='2.7.2',info
c=json.loads(get('/example?'+urllib.parse.urlencode({'name':name})))
req=urllib.request.Request(base+'/run',json.dumps({'config':c,'mode':'offset'}).encode(),{'Content-Type':'application/json','X-AptCas-Token':token})
with urllib.request.urlopen(req,timeout=240) as r:d=json.load(r)
p=d['provenance'];n=404 if a.local_only else 18
assert len(d['rows'])==p['candidate_count']==p['model_computable']==n,p
if not a.local_only:assert p['requested_backend']=='vienna' and p['external_engine_completed']==n and p['external_engine_failed']==0,p
with zipfile.ZipFile(io.BytesIO(base64.b64decode(d['archive']))) as z:
    m=json.loads(z.read('manifest.json'));assert z.testzip() is None
    assert all(hashlib.sha256(z.read(k)).hexdigest()==v for k,v in m['sha256'].items())
print(json.dumps({'status':'PASS_LOCAL_ONLY' if a.local_only else 'PASS_VIENNA_HTTP','candidate_count':n,'info':info,'provenance':p},indent=2))
