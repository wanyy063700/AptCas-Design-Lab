import copy, csv, io, json, math, zipfile, hashlib
from collections import Counter
import pytest
from aptcas.unified import *
from aptcas.unified_export import bundle, summary
from aptcas.small_molecule import competition_curve
from aptcas.structure import analyze_structure, pair_table

def fixture(**kw):
    c=defaults('Synthetic 47 nt');c.update(kw);return c

def fixed(**kw):
    c=fixture(start_min=1,start_max=1,length_min=12,length_max=12);c.update(kw);return c

@pytest.mark.parametrize('preset,n',[('Synthetic 42 nt',224),('Synthetic 47 nt',259)])
def test_reference_counts(preset,n):
    assert len(enumerate_designs(validate(defaults(preset))))==n

def test_threshold_gates_are_distinct():
    rr=screen(fixture());r=next(q for q in rr['candidates'] if q['checks']['blank']=='PASS' and q['checks']['net_pp']=='PASS')
    assert r['blank_pct']<=5 and r['focus_net_pp']>=.5
    assert r['checks']['total']==r['checks']['guide']=='FAIL'
    assert r['overall_status']=='NOT_MET'
    assert not rr['feasibility']['goal_possible_in_model']
    assert rr['feasibility']['max_focus_total_pct']==pytest.approx(9.800051762947)
    assert not any(q['overall_status']=='MODEL_CRITERIA_MET_UNVALIDATED' for q in rr['candidates'])

def test_single_edits_all_types():
    c=validate(fixed());rows=enumerate_designs(c,'variants',(1,12));k=Counter(r['edit_type'] for r in rows)
    assert len(rows)==93
    assert k['Mismatch']==36 and k['Insertion']==44 and k['Deletion']+k['Terminal deletion']==12
    assert len({r['candidate'] for r in rows})==len(rows)
    for r in rows:
        assert len(r['blocker'])==r['blocker_length'];assert len(pair_table(r['designed_db']))==len(c['aptamer'])+len(r['blocker'])
        assert len([x for x in r['alignment']['columns'] if x['bi'] is not None])==len(r['blocker'])

def test_all_substitution_bases_and_ends():
    c=validate(fixed(sub_positions='1,-1',ins_enabled=False,del_enabled=False));rs=enumerate_designs(c,'variants',(1,12));assert len(rs)==7
    for p in [1,12]:
        v=[r for r in rs if r['operation'].startswith(f'sub:{p}:')];assert len(v)==3
        assert len({r['blocker'][p-1] for r in v})==3

def test_two_substitutions():
    c=validate(fixed(max_substitutions=2,ins_enabled=False,del_enabled=False));rs=enumerate_designs(c,'variants',(1,12));assert Counter(r['edit_type'] for r in rs)['Double mismatch']==594

def test_insertions_two_nt():
    c=validate(fixed(sub_enabled=False,del_enabled=False,ins_positions='5',ins_lengths=[1,2]));rs=enumerate_designs(c,'variants',(1,12));assert len(rs)==1+4+16
    assert Counter(r['inserted_nt'] for r in rs)=={0:1,1:4,2:16}

def test_deletions_various_lengths():
    c=validate(fixed(sub_enabled=False,ins_enabled=False,del_positions='5,-1',del_lengths=[1,2]));rs=enumerate_designs(c,'variants',(1,12));assert len(rs)==4;assert sum(r['deleted_nt']==2 for r in rs)==1

@pytest.mark.parametrize('a,b,expected',[(2,2,9),(1,2,16),(2,1,4)])
def test_loop_enum_and_topology(a,b,expected):
    c=validate(fixed(sub_enabled=False,ins_enabled=False,del_enabled=False,loop_enabled=True,loop_positions='5',loop_a_len=a,loop_b_len=b));rs=enumerate_designs(c,'variants',(1,12));assert len(rs)==expected+1
    for r in rs[1:]:
        assert r['inserted_nt']==b and r['deleted_nt']==a
        st=analyze_structure([c['aptamer'],r['blocker']],['DNA','DNA'],r['designed_db']);assert st['counts']['internal_loop']==1

def test_combined_nonoverlap():
    c=validate(fixed(sub_positions='2',ins_positions='6',del_positions='10',combined=True));rs=enumerate_designs(c,'variants',(1,12));assert any(r['edit_type']=='Combined' for r in rs)
    assert all(';' in r['operation'] for r in rs if r['edit_type']=='Combined')

def test_terminal_coordinates_with_tails():
    c=validate(fixed(sub_enabled=False,ins_enabled=False,del_enabled=False,extension_5='AAC',extension_3='TTC',manual_edits='del:12:1'));rs=enumerate_designs(c,'variants',(1,12));r=rs[1];al=r['alignment']['columns'];assert al[0]['bi']==len(r['blocker'])-1 and al[0]['ai'] is None
    assert al[-1]['bi']==0 and al[-1]['ai'] is None
    assert r['blocker'].startswith('AAC') and r['blocker'].endswith('TTC')

def test_max_count_no_truncation():
    with pytest.raises(ValueError,match='静默截断'):enumerate_designs(validate(fixture(max_generated=10)))

def test_custom_rna_and_mixed_na():
    for mb in ['RNA','DNA']:
        c=defaults();c.update(aptamer='AUGCGCUAAUGGCGCUAU',a_material='RNA',b_material=mb,length_min=8,length_max=8,start_min=1,start_max=1,require_guide=False,target_kd=None)
        r=screen(c)['candidates'][0];assert r['local_Tm_C'] is None and r['KdB_nM'] is None and r['curve']==[]
        assert r['overall_status']=='NEEDS_CALCULATION';assert set(r['blocker'])<=set('ACGU' if mb=='RNA' else 'ACGT')

def test_indels_mismatches_na_no_fake_kd():
    r=screen(fixed(),'variants',(1,12));assert all(x['KdB_nM'] is None for x in r['candidates'] if x['edit_type']!='Reference')

def test_tails_require_explicit_local_reference_optin():
    r=screen(fixed(extension_3='ACGTACGT'))['candidates'][0];assert r['KdB_nM'] is None and len(r['guides'])==1
    r=screen(fixed(extension_3='ACGTACGT',allow_local_tails=True))['candidates'][0];assert r['KdB_source'].endswith('TAILS_IGNORED') and r['guides'][0]['designed_unpaired_nt']==8

def test_missing_kd_no_imputed_release():
    r=screen(fixed(target_kd=None,require_guide=False))['candidates'][0];assert r['curve']==[] and r['checks']['blank']=='NA' and r['overall_status']=='NEEDS_CALCULATION'

def test_manual_measured_record_exact_conditions_and_sequence():
    c=validate(fixed(require_guide=False,goal_total_pct=0,max_blank_pct=100,min_net_pp=0));r=enumerate_designs(c)[0];rec=kd_record(c,r,2.5,'test fixture, not actual experiment');rec['kind']='measured';c['measured_kdb_rows']=[rec]
    row=evaluate(c,r);assert row['KdB_nM']==2.5 and row['checks']['affinity_evidence']=='PASS' and row['overall_status']=='MODEL_CRITERIA_MET_UNVALIDATED'
    c['na_mM']=200;assert not evaluate(c,r)['KdB_source'].startswith('USER_SUPPLIED')
    c['na_mM']=100;rec['kind']='assumed';assert evaluate(c,r)['checks']['affinity_evidence']=='NA'

def test_inverse_dose_mass_balance():
    c=validate(fixed());r=evaluate(c,enumerate_designs(c)[0]);b=r['blank_pct']/100
    for f in [b+.25*(1-b),b+.5*(1-b),b+.95*(1-b)]:
        d=dose_for_fraction(c,r['KdB_nM'],f,b);q=competition_curve(c['a_nM'],c['b_nM'],r['KdB_nM'],c['target_kd'],[d],c['target_unit'],c['sample_uL'],c['recognition_uL'],c['cas_uL'])[0];assert q['total_free_B_pct']==pytest.approx(f*100,rel=1e-8)
    assert dose_for_fraction(c,r['KdB_nM'],1,b) is None

def test_units_and_dilution():
    c=validate(fixed());r=evaluate(c,enumerate_designs(c)[0]);q=next(q for q in r['curve'] if q['input_target']==15.);assert q['recognition_target']==pytest.approx(7.5);assert q['cas_target_nominal']==pytest.approx(1.5)
    c['target_kd']*=1e3;c['target_unit']='nM';c['focus_dose']*=1e3;c['target_doses']=[x*1e3 for x in c['target_doses']];rr=evaluate(c,enumerate_designs(c)[0]);assert rr['focus_total_pct']==pytest.approx(r['focus_total_pct'])

def test_export_integrity_and_guide():
    result=screen(fixed(extension_3='ACGTACGT',allow_local_tails=True,export_top=1));r=result['candidates'][0];z=zipfile.ZipFile(io.BytesIO(bundle(result)));assert z.testzip() is None
    man=json.loads(z.read('manifest.json'));assert man['version']==__import__('aptcas').__version__
    assert all(hashlib.sha256(z.read(k)).hexdigest()==v for k,v in man['sha256'].items());rows=list(csv.DictReader(io.StringIO(z.read('Table_S2_Candidate_Design_and_Filter_MODEL.csv').decode('utf-8-sig'))));assert rows[0]['overall_status']==r['overall_status'];assert rows[0]['check_total']==r['checks']['total']
    assert any(n.endswith('_Guide.svg') for n in z.namelist());assert len(r['guides'][0]['guide_5to3'])==41

def test_migration_v05_no_unsafe_kd_transfer():
    from aptcas.small_molecule import defaults as d
    old=d();old['measured_kdb_rows']=[{'foo':'old'}];new=migrate_v05(old);assert new['aptamer']==old['aptamer'] and not new['measured_kdb_rows'] and new['goal_total_pct']==50
