import copy, pytest
from aptcas.unified import defaults, validate, build_design
from aptcas.studio import selected_positions, within_region, preview, iter_parent_designs, BatchPlan


def context(length=20,**kw):
    c=defaults('Synthetic 47 nt');c.update(start_min=1,start_max=1,length_min=length,length_max=length,backend='none',**kw);c=validate(c)
    return c,build_design(c,1,length,'Reference','')


def test_drag_region_and_count():
    c,p=context();region=selected_positions(8,5,20)
    assert region=={5,6,7,8}
    assert preview(c,p,region)==(29,True) # 1 REF + 12 sub + 12 insert +4 del
    rs=list(iter_parent_designs(c,p,region));assert len(rs)==29
    assert all(within_region(r['operation'],region) for r in rs[1:])
    assert all(r['parent_candidate']==p['candidate'] for r in rs)


def test_disjoint_and_multibase_boundary():
    c,p=context(ins_lengths=[2],del_lengths=[2],sub_enabled=False)
    region={2,3,8,9}
    rs=list(iter_parent_designs(c,p,region));assert len(rs)==1+32+2
    assert all(within_region(r['operation'],region) for r in rs[1:])


def test_parent_preserved_extension():
    c,p=context(sub_enabled=True,ins_enabled=False,del_enabled=False)
    p=build_design(c,1,20,'Mismatch','sub:3:A' if p['reference_B'][2]!='A' else 'sub:3:C')
    c['extension_3']='TTAC';rs=list(iter_parent_designs(c,p,{3,4}));assert len(rs)==4
    assert all(r['blocker'][2]==p['blocker'][2] and r['blocker'].endswith('TTAC') for r in rs)
    assert rs[0]['core_B']==p['core_B'] and len(rs[0]['blocker'])==24
    assert preview(c,p,set())==(1,True)


def test_batches_no_truncation_and_history_snapshot():
    c,p=context();c['max_generated']=5
    plan=BatchPlan(c,'variants',(1,20),p,{5,6,7,8},batch_size=7)
    results=[]
    while plan.has_more:results.append(plan.next())
    assert [len(r['candidates']) for r in results]==[7,7,7,7,1]
    allr=[q for b in results for q in b['candidates']];assert len({q['candidate'] for q in allr})==29
    assert plan.total==29 and not results[-1]['batch']['has_more']
    assert results[0]['batch']['has_more'] and results[0]['batch']['processed']==7
    assert results[0]['config']['max_generated']==5


def test_beyond_old_5000_limit():
    c,p=context(length=30,max_substitutions=2,ins_enabled=False,del_enabled=False,combined=False)
    # use 30 nt mismatch plus add 3 nt insertions to exceed the former hard limit.
    c['ins_enabled']=True;c['ins_lengths']=[1,2,3]
    region=set(range(1,31));n,exact=preview(c,p,region);assert exact and n>5000
    plan=BatchPlan(c,'variants',(1,30),p,region,batch_size=1000);ids=[]
    while plan.has_more:ids.extend(q['candidate'] for q in plan.next()['candidates'])
    assert len(ids)==len(set(ids))==n


def test_reference_batches():
    c=defaults('Synthetic 47 nt');c.update(backend='none',max_generated=10)
    plan=BatchPlan(c,batch_size=30);ids=[]
    while plan.has_more:ids.extend(q['candidate'] for q in plan.next()['candidates'])
    assert len(ids)==len(set(ids))==259
