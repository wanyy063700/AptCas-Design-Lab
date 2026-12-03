import copy,json,io,zipfile,math
import pytest
import numpy as np
from aptcas.sequences import *
from aptcas.structure import *
from aptcas.equilibrium import *
from aptcas.engines import Conditions,parse_dimer_pf,pick_backend
from aptcas.cas import guide_design,PROFILES
from aptcas.workflow import default_config,analyze,summary_rows,load_config
from aptcas.export import result_zip,report_html,csv_bytes
from aptcas.visual import svg_structure

@pytest.mark.parametrize('mat,seq',[('DNA',' acgt\nACGT'),('RNA','acgu acgu')])
def test_clean(mat,seq):assert len(clean_sequence(seq,mat))==8
@pytest.mark.parametrize('seq,mat',[('', 'DNA'),('ACGU','DNA'),('ACTG','RNA'),('ACN','DNA'),('AC-G','DNA'),('A[2OMe]C','RNA'),('A1G','DNA'),('>x\nAC\n>y\nGT','DNA')])
def test_invalid_sequences(seq,mat):
 with pytest.raises(ValueError):clean_sequence(seq,mat)
@pytest.mark.parametrize('ma,mb',[('DNA','DNA'),('DNA','RNA'),('RNA','DNA'),('RNA','RNA')])
def test_revcomp(ma,mb):
 s='ACGTA' if ma=='DNA' else 'ACGUA'
 assert revcomp(revcomp(s,mb),ma)==s
@pytest.mark.parametrize('spec,expected',[('ins:0:TT','TTACGTAC'),('ins:6:TT','ACGTACTT'),('ins:3:AA','ACGAATAC'),('del:2:2','ATAC'),('sub:2:AA','AAATAC'),('replace:2:2:TTT','ATTTTAC'),('ins:1:TT;sub:5:G','ATTCGTGC')])
def test_edits(spec,expected):assert apply_edits('ACGTAC',spec).sequence==expected
@pytest.mark.parametrize('spec',['del:0:2','del:6:2','sub:7:A','ins:7:A','sub:2:T;del:2:1','del:2:3;ins:2:T','foo:1:T','ins:1:T;ins:1:A','del:1:6'])
def test_bad_edits(spec):
 with pytest.raises(ValueError):apply_edits('ACGTAC',spec)

def design(spec):
 a='GAGTTCACGATCGTACGCTAGCAGTACCTGAG';start=4;ref=revcomp(a[start-1:start-1+24]);v=apply_edits(ref,spec)
 al=alignment_from_reference_map(a,ref,v,start)
 ss=alignment_to_db(a,v.sequence,al)
 return analyze_structure([a,v.sequence],['DNA','DNA'],ss),v,al
@pytest.mark.parametrize('spec,bulge,internal',[('',0,0),('ins:10:TT',1,0),('del:10:2',1,0),('sub:10:AA',0,1),('replace:10:2:TTT',0,1),('ins:0:AAA',0,0),('ins:24:AAA',0,0)])
def test_motifs(spec,bulge,internal):
 st,v,al=design(spec)
 assert st['counts']['bulge']==bulge;assert st['counts']['internal_loop']==internal
 assert sorted(c['bi'] for c in al['columns'] if c['bi'] is not None)==list(range(len(v.sequence)))
 assert len(st['nucleotides'])==len(st['db'].replace('&',''))

def test_bulge_sizes():
 st,_,_=design('ins:10:TT');m=next(m for m in st['motifs'] if m['type']=='bulge')
 assert m['n_unpaired']==2 and {p.split(':')[0] for p in m['positions']}=={'B'}
 st,_,_=design('del:10:2');m=next(m for m in st['motifs'] if m['type']=='bulge');assert all(p.startswith('A:') for p in m['positions'])
 st,_,_=design('replace:10:2:TTT');m=next(m for m in st['motifs'] if m['type']=='internal_loop');assert sorted([m['size_left'],m['size_right']])==[2,3]

def test_hairpin():
 s=analyze_structure(['GCGAAACGC'],['RNA'],'(((...)))');assert s['counts']['hairpin']==1
 assert next(x for x in s['motifs'] if x['type']=='hairpin')['n_unpaired']==3
@pytest.mark.parametrize('db',['(((..))','([..])','((..))&...',')..(','++((..))'])
def test_bad_struct(db):
 with pytest.raises(ValueError):normalized_db(db,[8])

def test_pair_gu():
 assert pairing('G','U','RNA','RNA')=='GU'
 assert pairing('G','T','DNA','DNA')=='mismatch'
 assert pairing('G','U','DNA','RNA')=='mismatch'

def test_design_svg_has_unpaired():
 s,v,_=design('ins:10:TT');x=svg_structure(s)
 assert '#b32632' in x and 'USER_SPECIFIED' in x and '<svg' in x
 assert 'B:11' in x and 'B:12' in x

def test_alignment_actual_input():
 a='ATGCGCTA';ref=revcomp(a);b=ref[:3]+'TT'+ref[3:]
 al=align_to_window(a,b,1,8)
 assert sum(x['kind']=='gap_A' for x in al['columns'])==2
 assert 'NOT_STRUCTURE_PREDICTION' in al['note']
@pytest.mark.parametrize('a,b,kb',[(1e-7,1e-7,1e-9),(1e-8,2e-8,1e-5),(1e-6,1e-8,1e-15)])
def test_ab_analytic(a,b,kb):
 r=mass_balance({'A':a,'B':b},[('AB',{'A':1,'B':1},-math.log(kb))])['concentrations_M']
 # stable root of AB quadratic
 ab=2*a*b/(a+b+kb+math.sqrt((a+b+kb)**2-4*a*b))
 assert r['AB']==pytest.approx(ab,rel=1e-6)
 assert r['A']+r['AB']==pytest.approx(a,rel=1e-7)
 assert r['B']+r['AB']==pytest.approx(b,rel=1e-7)
@pytest.mark.parametrize('k',[1e2,1e8,1e15])
def test_homodimer_balance(k):
 r=mass_balance({'A':1e-7,'B':2e-7},[('AA',{'A':2},math.log(k)),('AB',{'A':1,'B':1},math.log(k)),('BB',{'B':2},math.log(k))])['concentrations_M']
 assert r['A']+2*r['AA']+r['AB']==pytest.approx(1e-7,rel=1e-7)
 assert r['B']+2*r['BB']+r['AB']==pytest.approx(2e-7,rel=1e-7)

def test_release_stoich_and_time():
 r=conditional_release(100,100,1,1,0.1,1e5,1e5,1200)
 assert 0<=r['net_release_nM']<=1.00001
 assert r['time_rows'][0]['net_release_nM']==pytest.approx(0,abs=1e-6)
 for t in r['time_rows']:assert min(t['AB_nM'],t['AP_nM'])>=-1e-7
@pytest.mark.parametrize('value',[0,-1,float('nan'),float('inf')])
def test_bad_kd(value):
 with pytest.raises(ValueError):conditional_release(100,100,value,10,1)

def test_condition_limits():
 with pytest.raises(ValueError):Conditions(celsius=100).validate()
 with pytest.raises(ValueError):Conditions(sodium_M=0).validate()

def test_pf_field_parser():
 x=parse_dimer_pf([-10.,-9.,-8.,-1.,-2.]);assert x['FcAB']==-8 and x['FA']==-1
 assert parse_dimer_pf(['..',-10.,-9.,-8.,-1.,-2.])==x
 with pytest.raises(RuntimeError):parse_dimer_pf([1,2,3])
@pytest.mark.parametrize('profile',['LbCas12a','AsCas12a','AacCas12b','LwaCas13a'])
def test_guides(profile):
 p=PROFILES[profile];mat='RNA' if '13' in profile else 'DNA';target=('ACGTACGCTAGCTAGTCAGTAGCTACGTA').replace('T','U' if mat=='RNA' else 'T')
 r=guide_design(target,mat,profile,p['inputs'][0],p['reporter'],p['length'])[0]
 assert r['spacer_5to3']==revcomp(target[:p['length']],'RNA');assert r['mismatch_count']==0
 assert r['guide_5to3'].endswith(r['spacer_5to3'])

def test_guide_material_guard():
 with pytest.raises(ValueError):guide_design('ACGT'*7,'DNA','LwaCas13a','ssRNA','ssRNA',28)

def test_dsdna_orientation():
 proto='ACGTCAGCTAGCTAGCATGC';s='TTTA'+proto
 rows=guide_design(s,'DNA',input_type='dsDNA')
 assert rows[0]['spacer_5to3']==proto.replace('T','U')
 assert rows[0]['activator_target_5to3']==revcomp(proto)
 assert len(rows[0]['spacer_5to3'])==20

def test_fixed_guide_insertion_visual():
 t='ACGTCAGCTAGCTAGCATGC';f=revcomp(t,'RNA');mut=t[:9]+'TT'+t[9:]
 r=guide_design(mut,'DNA',mode='fixed',fixed_spacer=f,target_length=22)[0]
 assert r['gap_count']==2

def test_workflow_no_fake_energies():
 c=default_config();c['backend']='none';r=analyze(c)
 assert len(r['candidates'])==6
 assert all(x['thermo'] is None and x['predicted'] is None for x in r['candidates'])
 assert r['candidates'][1]['designed']['counts']['bulge']==1
 assert all(x['AB_MFE_kcal_mol'] is None for x in summary_rows(r))

def test_measured_kd_candidate_only():
 c=default_config();c.update(backend='none',mechanism='protein_competition',protein_kd_nM=1.,measured_kdb_nM=10.,measured_kdb_candidate='REF')
 r=analyze(c)
 assert r['candidates'][0]['release'] is not None
 assert all(x['release'] is None for x in r['candidates'][1:])
 assert all(x['release_error'] for x in r['candidates'][1:])

def test_snapshot_immutable():
 c=default_config();c['backend']='none';r=analyze(c);c['a_sequence']='AAAA';assert r['config']['a_sequence']!='AAAA'

def test_zip_integrity_html_escape():
 c=default_config();c['backend']='none';c['title']='<script>alert(1)</script>';r=analyze(c)
 h=report_html(r);assert '<script>' not in h and '&lt;script&gt;' in h
 data=result_zip(r)
 with zipfile.ZipFile(io.BytesIO(data)) as z:
  assert z.testzip() is None;assert 'config_v04.json' in z.namelist()
  assert 'PREDICTED.svg' not in ' '.join(z.namelist())
  manifest=json.loads(z.read('manifest.json'));assert manifest['version']==__import__('aptcas').__version__
  raw=json.loads(z.read('results_MODEL_OUTPUT.json'));assert raw['candidates'][0]['thermo'] is None

def test_csv_formula():assert b"'=malicious" in csv_bytes([{'x':'=malicious'}])

def test_old_config_explicit_rejected():
 with pytest.raises(ValueError):load_config({'schema':'v0.3'})

@pytest.mark.parametrize('kind',['sub','ins','del'])
def test_scan_generates_valid(kind):
 ref='ACGTCGATCGATCGATCGTA';text=scan_edits(ref,[4,9],kind,2,'TT');assert len(variants_from_lines(ref,text))>1


def test_config_normalization_does_not_mutate_input():
 c=default_config();c['backend']='none';c['a_sequence']='\n'+c['a_sequence'].lower()+'\n';c['a_material']='dna';c['b_material']='dna'
 original=copy.deepcopy(c);r=analyze(c)
 assert c==original
 assert r['config']['a_sequence']==default_config()['a_sequence']
 assert r['config']['a_material']=='DNA'

def test_indels_contiguous_reference_coordinates():
 ref='ACGTACTG'
 v=apply_edits(ref,'ins:0:TT;del:4:2;ins:8:AA')
 assert v.sequence=='TTACGCTGAA'
 al=alignment_from_reference_map(revcomp(ref),ref,v,1)
 assert sorted(z['bi'] for z in al['columns'] if z['bi'] is not None)==list(range(len(v.sequence)))
 assert sorted(z['ai'] for z in al['columns'] if z['ai'] is not None)==list(range(len(ref)))

def test_multiple_independent_bulges():
 st,_,_=design('ins:4:TT;ins:17:AA')
 assert st['counts']['bulge']==2
 assert all(m['n_unpaired']==2 for m in st['motifs'] if m['type']=='bulge')
