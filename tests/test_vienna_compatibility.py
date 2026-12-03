"""Interface fixtures are not actual ViennaRNA outputs/experimental validation."""
import math
from types import SimpleNamespace
from unittest.mock import patch
import pytest
from aptcas.engines import parse_dimer_pf, R_KCAL
from aptcas.unified import defaults, validate, cond_for
from aptcas.studio import BatchPlan

T=25.; RT=R_KCAL*(T+273.15)

def energies(a,b,c):
    sep=a+b; low=min(sep,c)
    return dict(FA=a,FB=b,FcAB=c,FAB=low-RT*math.log1p(math.exp(-abs(sep-c)/RT)),F0AB=c-2.)

@pytest.mark.parametrize('layout',[
    ('FA','FB','FcAB','FAB'),
    ('FA','FB','FAB','FcAB'),
    ('F0AB','FAB','FcAB','FA','FB'),
    ('FA','FB','FcAB','FAB','F0AB'),
])
@pytest.mark.parametrize('prefix',['flat','structure','nested'])
def test_layouts(layout,prefix):
    d=energies(-2.1,-1.4,-4.2);v=[d[k] for k in layout]
    raw=v if prefix=='flat' else ['...&...',*v] if prefix=='structure' else ['...&...',v]
    got,order=parse_dimer_pf(raw,(d['FA'],d['FB']),T,return_layout=True)
    assert got['FcAB']==pytest.approx(d['FcAB'])
    aa=energies(-2.1,-2.1,-5.2)
    assert parse_dimer_pf(['...',*[aa[k] for k in layout]],(-2.1,-2.1),T,order)['FcAB']==pytest.approx(aa['FcAB'])

@pytest.mark.parametrize('wrapped',[False,True])
def test_named(wrapped):
    d=energies(-2.1,-1.4,-4.2);x=SimpleNamespace(**d)
    got=parse_dimer_pf(['...',x] if wrapped else x,(-2.1,-1.4),T)
    assert got['FcAB']==-4.2

def test_reject_bad_fields():
    with pytest.raises(RuntimeError,match='raw type='):
        parse_dimer_pf(['...',1,2,3],(-2.1,-1.4),T)

def test_reject_wrong_energies():
    with pytest.raises(RuntimeError,match='一致性'):
        parse_dimer_pf(['...',-2.1,-1.4,-4.2,13.0],(-2.1,-1.4),T)

def test_auto_reference_mg_and_batch_limit():
    c=defaults('Synthetic 42 nt');c.update(backend='vienna',mg_mM=10,max_engine_jobs=100)
    c=validate(c);assert cond_for(c).allow_reference and cond_for(c).magnesium_M==.01
    assert c['target_unit']=='uM' and c['target_kd']==6.
    with patch('aptcas.studio.capabilities',return_value={'vienna':{'installed':True}}):
        plan=BatchPlan(c,batch_size=500)
        assert plan.size==100
