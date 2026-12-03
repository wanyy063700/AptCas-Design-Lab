"""Release-level tests; mocked failure is not real-engine validation."""
import hashlib, io, json, zipfile
from unittest.mock import patch
import pytest
from aptcas import __version__, DISPLAY_VERSION
from aptcas.unified import defaults, validate, screen, kd_record
from aptcas.studio import BatchPlan
from aptcas.unified_export import bundle
from aptcas.provenance import fingerprint, atomic_path
from unified_cli import main


def cfg(**kwargs):
    c=defaults('Synthetic 42 nt')
    c.update(backend='none',start_min=1,start_max=1,length_min=8,length_max=8,export_top=1,**kwargs)
    return c

@pytest.mark.parametrize('key,value',[('guide_enabled','false'),('model_enabled',1),('a_material','dna'),('measured_kdb_rows',[{}]),('measured_kdb_rows',[None])])
def test_invalid_config(key,value):
    c=cfg();c[key]=value
    with pytest.raises(ValueError):validate(c)


def test_duplicate_kdb():
    c=validate(cfg());r=screen(c)['candidates'][0];q=kd_record(c,r,2,'assumption');c['measured_kdb_rows']=[q,dict(q,KdB_nM=4)]
    with pytest.raises(ValueError,match='Duplicate KdB'):validate(c)


def test_provenance_and_identity():
    a=screen(cfg(extension_5='AAA'));b=screen(cfg(extension_5='CCC'))
    ra,rb=a['candidates'][0],b['candidates'][0]
    assert ra['candidate']==rb['candidate'] and ra['design_sha256']!=rb['design_sha256']
    assert a['provenance']['config_sha256']==fingerprint(a['config'])
    assert a['provenance']['version']==__version__ and a['provenance']['model_computable']==0
    assert screen(a['config'])['candidates'][0]['design_sha256']==ra['design_sha256']
    with zipfile.ZipFile(io.BytesIO(bundle(a,export_top=2))) as z:
        m=json.loads(z.read('manifest.json'));p=json.loads(z.read('Run_provenance.json'))
        assert m['export_top']==2 and p==a['provenance'] and p['dependencies']['biopython']
        assert m['config_sha256']==fingerprint(json.loads(z.read('Project_config_v06.json')))
        assert all(hashlib.sha256(z.read(k)).hexdigest()==v for k,v in m['sha256'].items())
        assert DISPLAY_VERSION.encode() in z.read('Calculation_Report.html')
    a['config']['celsius']=30
    with pytest.raises(ValueError,match='run snapshot'):bundle(a)


def test_parent_guard_and_omitted_tails():
    p=screen(cfg(extension_5='AAA'))['candidates'][0];c=cfg();del c['extension_5'];del c['extension_3']
    b=BatchPlan(c,'variants',parent=p,region=set(),batch_size=1).next()
    assert b['candidates'][0]['blocker']==p['blocker']
    c['aptamer']='T'*42
    with pytest.raises(ValueError,match='Parent reference'):BatchPlan(c,'variants',parent=p,region=set(),batch_size=1).next()


def test_mock_engine_error_cli_retains_report(tmp_path,capsys):
    c=cfg();c['backend']='vienna';p=tmp_path/'c.json';p.write_text(json.dumps(c));out=tmp_path/'r.zip'
    with patch('aptcas.unified.capabilities',return_value={'vienna':{'installed':True,'version':'fixture'}}),patch('aptcas.unified.run_engine',side_effect=RuntimeError('fixture')):
        assert main(['--config',str(p),'--out',str(out),'--strict-engine'])==2
    assert 'WARNING' in capsys.readouterr().err
    with zipfile.ZipFile(out) as z:
        q=json.loads(z.read('Run_provenance.json'));assert q['external_engine_failed']==1 and q['model_computable']==0
        r=json.loads(z.read('results_MODEL.json'))['candidates'][0];assert r['KdB_nM'] is None and r['focus_total_pct'] is None


def test_atomic_preserves_old_file(tmp_path):
    p=tmp_path/'old.zip';p.write_bytes(b'old')
    with pytest.raises(RuntimeError):
        with atomic_path(p) as temp:
            temp.write_bytes(b'incomplete');raise RuntimeError('fixture')
    assert p.read_bytes()==b'old' and list(tmp_path.iterdir())==[p]


def test_cli_selected_not_found(tmp_path):
    c=cfg();p=tmp_path/'c.json';p.write_text(json.dumps(c));out=tmp_path/'r.zip'
    assert main(['--config',str(p),'--out',str(out),'--selected','missing'])==1
    assert not out.exists()
