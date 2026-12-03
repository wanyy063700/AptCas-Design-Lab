import io,json,math,zipfile,csv,hashlib,threading,urllib.request,urllib.error
import pytest
from Bio.SeqUtils import MeltingTemp as mt
from aptcas.small_molecule import (ATP_27,SYNTHETIC_42,SYNTHETIC_47,defaults,validate,screen,enumerate_candidates,
    competition_curve,_state,core_nn,unit_nM,sensitivity,salt_scan,selected_melt,designed_db)
from aptcas.small_export import bundle,summary
from aptcas.equilibrium import conditional_release,R_KCAL
from aptcas.sequences import revcomp
from aptcas.structure import pair_table


def tiny(**kw):return {**defaults(),'start_min':1,'start_max':2,'length_min':8,'length_max':9,'export_top':1,**kw}

def test_presets():
    assert len(SYNTHETIC_42)==42 and len(SYNTHETIC_47)==47 and SYNTHETIC_47[5:]==SYNTHETIC_42
    assert len(enumerate_candidates(validate(defaults())))==119

@pytest.mark.parametrize('unit,value',[('pM',5e8),('nM',5e5),('uM',500),('mM',.5),('M',.0005)])
def test_units(unit,value):assert unit_nM(value,unit)==pytest.approx(5e5)

@pytest.mark.parametrize('a,b,kb,l,kl',[(150,100,275/95,7500,6000),(100,100,1,1,.1),(100,200,1e-20,1,1),(200,100,1e8,1e7,1)])
def test_mass_conservation(a,b,kb,l,kl):
    z=_state(a,b,kb,l,kl)
    assert z['mass_error']<1e-7 and all(v>=0 for v in z.values())
    assert z['A_free_nM']+z['AB_nM']+z['AL_nM']==pytest.approx(a)
    assert z['B_free_nM']+z['AB_nM']==pytest.approx(b)
    assert z['L_free_nM']+z['AL_nM']==pytest.approx(l)

@pytest.mark.parametrize('c,expected',[(0, 5.0), (1, 5.357888931365025), (3, 6.0552195912048), (6, 7.057990433053571), (15, 9.800051762947188), (60, 19.880870411769756)])
def test_reference_case(c,expected):
    r=competition_curve(150,100,275/95,6.,[c],'uM',10,20,100)[0]
    assert r['total_free_B_pct']==pytest.approx(expected,abs=.005)
    assert r['recognition_target']==pytest.approx(.5*c)
    assert r['cas_target_nominal']==pytest.approx(.1*c)
    assert r['displacement_pct_of_initial_AB']==pytest.approx((r['total_free_B_pct']-5)/.95)
    legacy=conditional_release(150,100,275/95,c*500,6000)
    assert r['net_release_nM']==pytest.approx(legacy['net_release_nM'],abs=1e-5)

@pytest.mark.parametrize('updates',[{'sample_uL':26},{'recognition_uL':101},{'target_kd':0},{'max_mismatches':3},{'length_min':50},{'target_unit':'xx'},{'na_mM':1100,'k_mM':10},{'target_doses':[-1]},{'a_nM':float('nan')}])
def test_invalid_config(updates):
    with pytest.raises(ValueError):validate({**defaults(),**updates})

def test_nn_reference_thermodynamics():
    c=validate(defaults());a='ATGCGTCAAC';b=revcomp(a);r=core_nn(a,b,c)
    # With Mg=0 compare derived H/S to Biopython entropy-corrected two-state Tm.
    T=1000*r['local_DeltaH_kcal_mol']/(r['local_DeltaS_ref_cal_mol_K']+1.987*math.log((c['a_nM']-c['b_nM']/2)*1e-9))-273.15
    t=mt.Tm_NN(a,c_seq=b[::-1],nn_table=mt.DNA_NN3,dnac1=c['a_nM'],dnac2=c['b_nM'],Na=c['na_mM'],K=c['k_mM'],Mg=0,saltcorr=5)
    assert T==pytest.approx(t,abs=1e-8)
    assert r['local_Kd_ref_nM']==pytest.approx(math.exp(r['local_DeltaG_ref_kcal_mol']/(R_KCAL*(c['celsius']+273.15)))*1e9)
    assert 'Mg=0' in r['nn_scope']

def test_mismatch_enumeration_and_design_pairing():
    c=validate(tiny(start_max=1,length_max=8,max_mismatches=2,mismatch_positions='1,-1'))
    rows=enumerate_candidates(c);assert len(rows)==16 # 1 + 2*3 + 3*3
    assert len({r['candidate'] for r in rows})==16
    for r in rows:
        pt=pair_table(designed_db(c,r));assert sum(x>=0 for x in pt)==2*(r['core_length']-r['mismatch_count'])
    r=screen(c);assert all(x['KdB_nM'] is None for x in r['candidates'] if x['mismatch_count'])

def test_explicit_cap():
    with pytest.raises(ValueError,match='未静默截断'):screen(tiny(max_generated=1))

def test_no_engine():
    r=screen(tiny(backend='none'));assert all(x['predicted_db'] is None and x['KdB_nM'] is None and not x['curve'] for x in r['candidates'])
    with pytest.raises(ValueError):selected_melt(r,r['candidates'][0]['candidate'])

def test_default_has_no_full_guide():
    r=screen(tiny());assert all(not x['guides'] for x in r['candidates'])

def test_extension_guide_exposure():
    r=screen(tiny(start_max=1,length_max=8,extension_3='ACTGACTGACTG',spacer_length=20))['candidates'][0]
    assert len(r['blocker'])==20 and len(r['guides'])==1
    g=r['guides'][0];assert g['spacer_5to3']==revcomp(r['blocker'],'RNA') and len(g['guide_5to3'])==41
    assert g['designed_unpaired_nt']==12 and g['designed_longest_unpaired_run']==12
    assert 'activity' in g['status'].lower()

def test_kd_exact_candidate_override_and_salt_no_transfer():
    c=tiny(backend='none');b=enumerate_candidates(validate(c))[0]
    rec=dict(candidate=b['candidate'],aptamer=c['aptamer'],blocker=b['blocker'],KdB_nM=275/95,source='explicit assumption for test',conditions={'na_mM':c['na_mM']})
    c['measured_kdb_rows']=[rec];r=screen(c);q=next(x for x in r['candidates'] if x['candidate']==b['candidate'])
    assert q['focus_total_pct']==pytest.approx(9.800051762947,abs=1e-4)
    assert sum(x['KdB_nM'] is not None for x in r['candidates'])==1
    assert all(x['KdB_nM'] is None for x in salt_scan(r,b['candidate']))
    with pytest.raises(ValueError,match='条件不符'):screen({**c,'na_mM':200})
    with pytest.raises(ValueError,match='序列'):screen({**c,'extension_3':'A'})

def test_sensitivity_and_monotonicity():
    r=screen(tiny());q=r['candidates'][0];s=sensitivity(r,q['candidate']);assert len(s)==len(r['config']['target_doses'])*3
    for kl in r['config']['target_kd_sensitivity']:
        v=[x['total_free_B_pct'] for x in s if x['target_Kd']==kl];assert v==sorted(v)
    assert len(salt_scan(r,q['candidate']))==4

def test_export_manifest_and_csv_svg():
    r=screen(tiny(extension_3='ACTGACTGACTG',spacer_length=20));n=r['candidates'][0]['candidate'];scans={n:salt_scan(r,n)};z=zipfile.ZipFile(io.BytesIO(bundle(r,n,scans)))
    man=json.loads(z.read('manifest.json'));assert man['version']==__import__('aptcas').__version__
    for name,h in man['sha256'].items():assert hashlib.sha256(z.read(name)).hexdigest()==h
    rows=list(csv.DictReader(io.StringIO(z.read('Table_S2_Blocker_Thermodynamics_MODEL.csv').decode('utf-8-sig'))));assert len(rows)==4
    ds=list(csv.DictReader(io.StringIO(z.read('Table_S3_Blocker_Release_MODEL.csv').decode('utf-8-sig'))));assert len(ds)==4*len(r['config']['target_doses'])
    assert any(x.endswith('_crRNA_Alignment.svg') for x in z.namelist());assert any(x.endswith('_Release_MODEL.svg') for x in z.namelist());assert any(x.endswith('_Salt_MODEL.csv') for x in z.namelist())
    assert 'CONDITIONAL MODEL ONLY' in z.read('Calculation_Report.html').decode();assert 'NOT_PREDICTION' in z.read('figures/'+n+'_Designed_Duplex.svg').decode()

def test_small_web_roundtrip():
    from web_app import make_server
    srv=make_server(0);t=threading.Thread(target=srv.serve_forever,daemon=True);t.start();base=f'http://127.0.0.1:{srv.server_port}'
    def post(path,d):return urllib.request.urlopen(urllib.request.Request(base+path,json.dumps(d).encode(),headers={'Content-Type':'application/json','X-AptCasLocal':'1'}),timeout=20)
    try:
        assert b'AptCas 0.5' in urllib.request.urlopen(base+'/small').read()
        c=json.load(urllib.request.urlopen(base+'/api/small/config'));c.update(start_max=1,length_max=8,export_top=1)
        rr=json.load(post('/api/small/analyze',c));n=rr['names'][0];assert len(rr['names'])==1
        assert 'Conditional' in json.load(post('/api/small/detail',{'name':n}))['report']
        assert len(json.load(post('/api/small/salt',{'name':n})))==4
        with zipfile.ZipFile(io.BytesIO(post('/api/small/export',{'name':n}).read())) as z:assert 'Table_S2_Blocker_Thermodynamics_MODEL.csv' in z.namelist()
        with pytest.raises(urllib.error.HTTPError):post('/api/small/melt',{'name':n})
    finally:srv.shutdown();srv.server_close();t.join()

def test_feasibility_envelope():
    from aptcas.small_molecule import feasibility
    c=validate(defaults());f=feasibility(c)
    assert f['max_KdB_nM']==pytest.approx(275/95)
    assert f['max_focus_total_pct']==pytest.approx(9.800051762947,abs=1e-6)
    assert f['goal_possible_in_model'] is False
    for kb in (1e-5,.1,1.,f['max_KdB_nM']):
        q=competition_curve(c['a_nM'],c['b_nM'],kb,c['target_kd'],[c['focus_dose']],c['target_unit'],10,20,100)[0]
        assert q['total_free_B_pct']<=f['max_focus_total_pct']+1e-8
    assert feasibility(validate({**defaults(),'a_nM':90}))['status']=='NO_FINITE_POSITIVE_KDB_MEETS_BLANK'
