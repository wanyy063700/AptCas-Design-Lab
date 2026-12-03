"""Real backend smoke tests: skipped when the binary engine is unavailable.
No mock results are reported as real ViennaRNA/NUPACK results.
"""
import importlib.util
import pytest
from aptcas.engines import *
from aptcas.sequences import revcomp

@pytest.mark.parametrize('engine,module',[('vienna','RNA'),('nupack','nupack')])
@pytest.mark.parametrize('material',['DNA','RNA'])
def test_actual_backend(engine,module,material):
 if engine=='nupack':pytest.skip('NUPACK license-disabled in RC3')
 if importlib.util.find_spec(module) is None:pytest.skip(f'{module} not installed — not numerically validated here')
 a='ACGTCAGCGATCGACTAGTCGATC';b=revcomp(a)
 if material=='RNA':a=a.replace('T','U');b=b.replace('T','U')
 r=run_engine(a,b,material,material,Conditions(),engine)
 assert r['complexes']['AB']['status']=='OK'
 assert r['complexes']['AB']['association_DeltaG_kcal_mol']<0
 v=r['equilibrium']['concentrations_M']
 assert v['A']+2*v.get('AA',0)+v.get('AB',0)==pytest.approx(1e-7,rel=1e-5)
 assert len(r['pair_probabilities'])>0

@pytest.mark.parametrize('ma,mb',[('DNA','RNA'),('RNA','DNA')])
def test_actual_mixed_nupack(ma,mb):
 pytest.skip('NUPACK license-disabled in RC3')
 a='ACGTCAGCGATCGACTAGTCGATC';a=a if ma=='DNA' else a.replace('T','U');b=revcomp(a,mb)
 r=run_engine(a,b,ma,mb,Conditions(),'nupack');assert r['engine']=='NUPACK'
