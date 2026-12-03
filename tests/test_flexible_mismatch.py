"""v0.7.2: arbitrary substitution counts, exact mode, run limits and streaming."""
import itertools, math, pytest
from aptcas.unified import defaults, validate, build_design, substitution_count, substitution_groups, enumerate_designs
from aptcas.studio import preview, iter_parent_designs, BatchPlan, within_region


def setup(n=20, **kw):
    c=defaults('Synthetic 42 nt');c.update(backend='none',start_min=1,start_max=1,length_min=n,length_max=n,ins_enabled=False,del_enabled=False,loop_enabled=False,combined=False,guide_enabled=False,model_enabled=False)
    c.update(kw);c=validate(c)
    return c,build_design(c,1,n,'Reference','')

@pytest.mark.parametrize('mode,k,expected',[('up_to',3,694),('up_to',4,1909),('up_to',5,3367),('exact',3,541),('exact',4,1216),('exact',6,730)])
def test_counts(mode,k,expected):
    c,p=setup(max_substitutions=k,substitution_mode=mode);region=set(range(5,11))
    assert preview(c,p,region)==(expected,True)
    rs=list(iter_parent_designs(c,p,region));assert len(rs)==expected
    assert len({r['candidate'] for r in rs})==expected
    assert all(within_region(r['operation'],region) for r in rs[1:])
    assert all(r['mismatch_count']==k if mode=='exact' else 1<=r['mismatch_count']<=k for r in rs[1:])

@pytest.mark.parametrize('region,k,cap,mode',[(set(range(1,7)),3,1,'exact'),({1,2,3,7,8,9},4,2,'exact'),({1,3,5,7,9},5,1,'exact'),(set(range(2,8)),5,2,'up_to'),(set(range(1,5)),4,2,'exact')])
def test_run_constraint_matches_bruteforce(region,k,cap,mode):
    c,p=setup(max_substitutions=k,max_consecutive_substitutions=cap,substitution_mode=mode)
    def valid(ps):
        ps=set(ps);return not any(all(x in ps for x in range(y,y+cap+1)) for y in ps)
    counts=sum(3**i for i in (range(1,k+1) if mode=='up_to' else [k]) for ps in itertools.combinations(sorted(region),i) if valid(ps))
    rs=list(iter_parent_designs(c,p,region));assert len(rs)==1+counts==preview(c,p,region)[0]
    for r in rs[1:]:assert valid([int(x.split(':')[1]) for x in r['operation'].split(';')])

def test_exact_with_too_small_region_and_reference_retained():
    c,p=setup(max_substitutions=10,substitution_mode='exact');assert preview(c,p,{3,4})==(1,True)
    assert len(list(iter_parent_designs(c,p,{3,4})))==1

def test_large_count_without_materializing():
    c,p=setup(max_substitutions=10,substitution_mode='up_to');r=set(range(1,21))
    n=sum(math.comb(20,i)*3**i for i in range(11));assert preview(c,p,r)==(n,True)
    # the first batch is obtained without enumerating billions of candidate sequences
    plan=BatchPlan(c,'variants',(1,20),p,r,batch_size=8);plan.total=n
    res=plan.next();assert res['batch']['size']==8 and res['batch']['has_more'] and res['batch']['total']==n

@pytest.mark.parametrize('mode', ['exact','up_to'])
def test_parent_edits_kept(mode):
    c,p=setup(max_substitutions=3,substitution_mode=mode,max_consecutive_substitutions=2)
    ref=p['reference_B'];s=';'.join(f'sub:{i}:{next(x for x in "ACGT" if x!=ref[i-1])}' for i in [5,6])
    p=build_design(c,1,20,'Double mismatch',s);c['extension_3']='AG'
    region={4,5,6,7,8,9,12};rs=list(iter_parent_designs(c,p,region));assert len(rs)==preview(c,p,region)[0]
    for r in rs:
        assert r['blocker'].endswith('AG')
        assert r['operation'].startswith(s)
        pos={int(x.split(':')[1]) for x in r['operation'].split(';')}
        assert not any({i,i+1,i+2}<=pos for i in pos)
        if r is not rs[0] and mode=='exact':assert len(pos)==5
    assert len(rs)>1

@pytest.mark.parametrize('combined,mode,cap',[(True,'exact',2),(True,'up_to',0),(False,'exact',1)])
def test_mixed_preview_matches_enumerator(combined,mode,cap):
    c,p=setup(max_substitutions=3,substitution_mode=mode,max_consecutive_substitutions=cap,ins_enabled=True,del_enabled=True,combined=combined,loop_enabled=True,loop_a_len=1,loop_b_len=1)
    region={2,3,4,8,9};expected=preview(c,p,region);rs=list(iter_parent_designs(c,p,region));assert expected==(len(rs),True);assert len({r['candidate'] for r in rs})==len(rs)

def test_non_parent_fullscan_exact():
    c,p=setup(n=8,max_substitutions=3,substitution_mode='exact',sub_positions='1,2,4,5',max_consecutive_substitutions=1)
    assert len(enumerate_designs(c,'variants',(1,8)))==1 # only 2 independent positions possible

def test_old_config_backward_compatible():
    c,p=setup();c.pop('substitution_mode');c.pop('max_consecutive_substitutions');c=validate(c);assert c['substitution_mode']=='up_to' and c['max_consecutive_substitutions']==0

def test_batches_exact_5_subs():
    c,p=setup(max_substitutions=5,substitution_mode='exact');r=set(range(1,7));n,exact=preview(c,p,r);assert (n,exact)==(1459,True)
    plan=BatchPlan(c,'variants',(1,20),p,r,batch_size=200);plan.total=n;ids=[]
    while plan.has_more:ids.extend(q['candidate'] for q in plan.next()['candidates'])
    assert len(ids)==len(set(ids))==n and plan.total==n
