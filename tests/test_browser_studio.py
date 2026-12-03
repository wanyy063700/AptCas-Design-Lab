"""Browser API verification against the existing scientific engine and desktop BatchPlan."""
import io,json,hashlib,zipfile,threading,urllib.request,urllib.error,math
import pytest
from nar_browser import make_server,example
from aptcas.unified import screen
from aptcas.studio import BatchPlan,within_region
from browser_studio import StudioSession


def checked_zip(data):
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        m=json.loads(z.read('manifest.json'))
        assert set(z.namelist())==set(m['sha256'])|{'manifest.json'}
        assert all(hashlib.sha256(z.read(k)).hexdigest()==v for k,v in m['sha256'].items())
        return {k:z.read(k) for k in z.namelist()}

@pytest.fixture
def api():
    server=make_server(0);t=threading.Thread(target=server.serve_forever,daemon=True);t.start();base=f'http://127.0.0.1:{server.server_port}'
    def post(path,q=None,raw=False):
        r=urllib.request.Request(base+path,json.dumps(q or {}).encode(),{'Content-Type':'application/json','X-AptCas-Token':server.token})
        with urllib.request.urlopen(r,timeout=120) as f:return f.read() if raw else json.load(f)
    yield post
    server.shutdown();server.server_close();t.join()


def record_map(rs):
    return {r['design_sha256']:(r['blocker'],r['operation'],r['KdB_nM'],r['blank_pct'],r['focus_total_pct']) for r in rs}


def test_browser_region_batches_and_history(api):
    c=example('ATP variants');c.update(sub_positions='5,6,7,8,9,10',ins_enabled=False,del_enabled=False,loop_enabled=False)
    q=dict(config=c,mode='variants',window=[1,12],batch_size=50)
    p=api('/preview',q);assert p['count']=='154' and p['exact'] and p['batches']=='4'
    d=api('/start',q);j=d['batch']['job'];bs=[d['batch']]
    with pytest.raises(urllib.error.HTTPError) as e:api('/start',q)
    assert e.value.code==400
    while d['state']['can_continue']:
        d=api('/next');bs.append(d['batch'])
    assert [b['count'] for b in bs]==[50,50,50,4]
    result=api('/results',{'job':j});assert result['total']==154 and len(result['rows'])==100
    second=api('/results',{'job':j,'page':2});assert len(second['rows'])==54
    filtered=api('/results',{'job':j,'edit':'Double mismatch'});assert filtered['matched']==135
    assert api('/results',{'job':j,'status':'known'})['matched']==0
    records=[]
    for b in bs:
        files=checked_zip(api('/archive',{'batch':b['id']},True));r=json.loads(files['results_MODEL.json']);records+=r['candidates'];assert r['provenance']['config_sha256']==b['config_sha256']
    baseline=screen(c,'variants',(1,12));assert len(records)==len(record_map(records))==154
    assert record_map(records)==record_map(baseline['candidates'])
    assert all(r['KdB_nM'] is None for r in records)
    outer=checked_zip(api('/archive',{'job':j},True));meta=json.loads(outer['History.json']);assert meta['jobs'][0]['status']=='COMPLETE'
    assert len(meta['batches'])==4
    for b in bs:checked_zip(outer[b['id']+'_MODEL.zip'])


def test_browser_parent_tails_and_existing_edits(api):
    c=example('ATP offset');c.update(backend='none',guide_enabled=False);c['offset'].update(core_min=8,core_max=8,start_min=1,start_max=1,total_length=24,direction='5prime')
    d=api('/start',dict(config=c,mode='offset',batch_size=10));bid=d['batch']['id'];loc={'batch':bid,'index':0}
    parent=api('/detail',loc)['record'];assert parent['tail_5']=='T'*16 and not parent['tail_3']
    c.update(sub_enabled=True,max_substitutions=1,sub_positions='',ins_enabled=False,del_enabled=False,loop_enabled=False,combined=False,manual_edits='')
    c.pop('extension_5',None);c.pop('extension_3',None)
    q=dict(config=c,mode='parent',parent=loc,region=[3,4],batch_size=4)
    assert api('/preview',q)['count']=='7';d=api('/start',q);bs=[d['batch']]
    while d['state']['can_continue']:d=api('/next');bs.append(d['batch'])
    j=bs[0]['job'];rows=api('/results',{'job':j})['rows'];assert len(rows)==7 and all(r['tail_5']==parent['tail_5'] and r['parent_blocker']==parent['blocker'] for r in rows)
    edit=next(r for r in rows if r['operation'].startswith('sub:3:'));p2loc={'batch':edit['batch_id'],'index':edit['row_index']};p2=api('/detail',p2loc)['record']
    c2=dict(c,ins_enabled=True,ins_lengths=[1],sub_enabled=True,del_enabled=True,del_lengths=[1],loop_enabled=False)
    q2=dict(config=c2,mode='parent',parent=p2loc,region=[3,5,6],batch_size=50)
    p=api('/preview',q2);d=api('/start',q2);assert d['batch']['count']==int(p['count'])
    f=checked_zip(api('/archive',{'batch':d['batch']['id']},True));r=json.loads(f['results_MODEL.json']);assert all(v['tail_5']==parent['tail_5'] and v['operation'].startswith(p2['operation']) for v in r['candidates'])
    assert all(within_region(v['operation'][len(p2['operation']):].lstrip(';'),{3,5,6}) for v in r['candidates'])
    plan=BatchPlan(c2,'variants',(1,8),p2,[3,5,6],50);assert record_map(plan.next()['candidates'])==record_map(r['candidates'])
    assert len(api('/state')['jobs'])==3
    bad=dict(q2,config={**c2,'aptamer':'T'+c2['aptamer'][1:]})
    with pytest.raises(urllib.error.HTTPError):api('/preview',bad)
    with pytest.raises(urllib.error.HTTPError):api('/reset')
    assert not api('/reset',{'confirm':True})['jobs']


def test_browser_preview_modes_and_families(api):
    c=example('ATP variants');q=dict(config=c,mode='variants',window=[1,12],batch_size=1000)
    assert api('/preview',q)['count']=='883';d=api('/start',q);assert d['batch']['count']==883 and not d['state']['can_continue']
    rows=checked_zip(api('/archive',{'batch':d['batch']['id']},True));r=json.loads(rows['results_MODEL.json']);types={x['edit_type'] for x in r['candidates']}
    assert {'Reference','Mismatch','Double mismatch','Insertion','Deletion','Internal loop design'}<=types
    assert record_map(r['candidates'])==record_map(screen(c,'variants',(1,12))['candidates'])
    c=example('ATP offset');assert api('/preview',dict(config=c,mode='offset',batch_size=50))['count']=='404'
    c.update(start_min=1,start_max=2,length_min=8,length_max=10);assert api('/preview',dict(config=c,mode='reference',batch_size=50))['count']=='6'
    c=example('ATP variants');c.update(aptamer='ACGT'*10,length_min=30,length_max=30,sub_positions='',max_substitutions=2,ins_enabled=True,ins_lengths=[1,2,3],del_enabled=False,loop_enabled=False,guide_enabled=False)
    q=dict(config=c,mode='variants',window=[1,30],batch_size=1000);p=api('/preview',q);assert int(p['count'])==1+30*3+math.comb(30,2)*9+29*(4+16+64)>5000
    # Exceed the old whole-task ceiling even if max_generated is lower than batch size.
    c['max_generated']=5;d=api('/start',q);assert d['batch']['count']==1000 and d['state']['can_continue']


def test_browser_preview_large_and_manual_state():
    s=StudioSession()
    try:
        c=example('ATP variants');c.update(aptamer='ACGT'*15,length_min=60,length_max=60,max_substitutions=30,sub_positions='',ins_enabled=False,del_enabled=False,loop_enabled=False)
        p=s.preview(dict(config=c,mode='variants',window=[1,60],batch_size=100));assert p['exact'] and int(p['count'])>2**53
        assert isinstance(p['count'],str)
    finally:s.close()


def test_browser_vienna_continuation_when_available(api):
    from aptcas.engines import capabilities
    if not capabilities()['vienna']['installed']:pytest.skip('ViennaRNA unavailable — browser external-engine continuation not validated here')
    c=example('ATP variants');c.update(backend='vienna',sub_positions='5,6',max_substitutions=1,ins_enabled=False,del_enabled=False,loop_enabled=False,max_engine_jobs=3)
    q=dict(config=c,mode='variants',window=[1,12],batch_size=100)
    p=api('/preview',q);assert p['count']=='7' and p['batch_size']==3
    d=api('/start',q);bs=[d['batch']]
    while d['state']['can_continue']:d=api('/next');bs.append(d['batch'])
    assert [b['count'] for b in bs]==[3,3,1]
    assert all(b['provenance']['external_engine_completed']==b['count'] and b['provenance']['external_engine_failed']==0 for b in bs)
    rs=[]
    for b in bs:rs+=json.loads(checked_zip(api('/archive',{'batch':b['id']},True))['results_MODEL.json'])['candidates']
    baseline=screen({**c,'max_engine_jobs':100},'variants',(1,12))
    assert record_map(rs)==record_map(baseline['candidates'])
