"""Regression for v0.7.3 fixed-total-length partial complement designs."""
import copy, io, json, zipfile, pytest
from aptcas.offset import count_offset, iter_offset, validate_offset, longest_common_run
from aptcas.unified import defaults, validate, screen, evaluate, feasibility
from aptcas.sequences import revcomp
from aptcas.studio import BatchPlan, iter_parent_designs
from aptcas.unified_export import bundle, summary, tradeoff_front

def config(**o):
    c=defaults('Synthetic 42 nt');c.update(backend='none',goal_total_pct=90.,offset=o);return validate(c)

@pytest.mark.parametrize('direction,n',[('5prime',459),('3prime',459),('ends',899),('all_splits',4539)])
def test_count_and_geometry(direction,n):
    c=config(direction=direction);rs=list(iter_offset(c));assert count_offset(c)==len(rs)==n
    assert len({r['candidate'] for r in rs})==n
    for r in rs:
        l=r['core_length'];assert r['blocker_length']==24==len(r['blocker']);assert r['designed_wc_bp']==l
        assert r['core_B']==revcomp(c['aptamer'][r['start1']-1:r['end1']]);assert r['blocker']==r['tail_5']+r['core_B']+r['tail_3']
        assert r['tail_5_nt']+r['tail_3_nt']==24-l and r['mismatch_count']==0
        assert r['designed_db'].count('(')==r['designed_db'].count(')')==l
        assert r['offset_longest_wc_run_bp']>=l+r['offset_register_extra_wc_bp']

def test_motif_and_ends_and_extra_wc():
    c=config(total_length=12,core_min=8,core_max=8,start_min=2,start_max=2,direction='all_splits',motif_5='AG',motif_3='TC')
    rs=list(iter_offset(c));assert len(rs)==5
    r=rs[2];assert r['tail_5']=='AG' and r['tail_3']=='TC'
    # Deliberately extend core at both ends using complementary neighboring bases.
    a=c['aptamer'];c['offset'].update(motif_5=revcomp(a[9:11]),motif_3=revcomp(a[:1]),total_length=11)
    r=next(r for r in iter_offset(c) if r['tail_5_nt']==2);assert r['offset_register_extra_wc_bp']==3
    assert r['offset_longest_wc_run_bp']>=11

def test_rna_and_mixed_design():
    c=config(total_length=10,core_min=8,core_max=8,start_min=1,start_max=1,direction='5prime');c['b_material']='RNA';r=next(iter_offset(c));assert r['tail_5']=='UU' and 'T' not in r['blocker'];assert r['designed_wc_bp']==8

@pytest.mark.parametrize('o',[dict(total_length=7),dict(core_min=25),dict(core_max=43),dict(direction='unknown'),dict(motif_5='U'),dict(start_min=5,start_max=2)])
def test_invalid(o):
    with pytest.raises(ValueError):validate_offset(config(**o))

def test_no_windows():
    c=config(start_min=42,core_min=8,core_max=8)
    assert count_offset(c)==0
    with pytest.raises(ValueError,match='没有合法'):BatchPlan(c,'offset')

def test_batches_and_parent_tail_preservation():
    c=config(total_length=12,core_min=8,core_max=10,start_min=1,start_max=3,direction='all_splits');p=BatchPlan(c,'offset',batch_size=7);expected=count_offset(c);assert p.total==expected
    rows=[]
    while p.has_more:rows.extend(p.next()['candidates'])
    assert len(rows)==len({r['candidate'] for r in rows})==expected==p.total
    r=next(q for q in rows if q['tail_5_nt'] and q['tail_3_nt']);cc=copy.deepcopy(c);cc.update(extension_5=r['tail_5'],extension_3=r['tail_3'],ins_enabled=False,del_enabled=False,sub_enabled=True)
    rr=list(iter_parent_designs(cc,r,{2}));assert len(rr)==4 and rr[0]['blocker']==r['blocker']
    assert all(q['tail_5']==r['tail_5'] and q['tail_3']==r['tail_3'] for q in rr)

def test_local_reference_not_fabricated_and_bound():
    c=config(total_length=24,core_min=12,core_max=12,start_min=1,start_max=1,direction='5prime');c['backend']='local_nn_reference';r=next(iter_offset(c));q=evaluate(c,r);assert q['local_Tm_C'] is not None and q['KdB_nM'] is None and q['blank_pct'] is None
    c['allow_local_tails']=True;q=evaluate(c,r);assert 'TAILS_IGNORED' in q['KdB_source'] and q['focus_total_pct']>=q['blank_pct'];assert q['checks']['affinity_evidence']=='NA'
    f=feasibility(c);assert f['max_focus_total_pct']==pytest.approx(9.800051762947);assert not f['goal_possible_in_model']

def test_export_and_pareto():
    c=config(total_length=12,core_min=8,core_max=8,start_min=1,start_max=2,direction='ends');c.update(backend='local_nn_reference',allow_local_tails=True,export_top=1);r=screen(c,'offset');z=zipfile.ZipFile(io.BytesIO(bundle(r)));assert z.testzip() is None;assert 'figures/Batch_Tradeoff_MODEL.svg' in z.namelist()
    s=summary(r['candidates'][0]);assert s['tail_5_nt']+s['tail_3_nt']==4 and s['offset_longest_wc_run_bp']>=8
    assert json.loads(z.read('Project_config_v06.json'))['offset']['motif_5']=='T'
    assert tradeoff_front([dict(blank_pct=x,focus_total_pct=y) for x,y in [(1,4),(2,3),(1,5),(3,8),(3,8),(4,None)]])==[(1,5),(3,8)]
