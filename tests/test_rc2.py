from unittest.mock import patch
import pytest
from aptcas.engines import capabilities, run_engine, nupack_analyze, Conditions, EngineUnavailable
from aptcas.unified import defaults, screen
from aptcas.studio import BatchPlan

def test_disabled_engine_never_imported():
    with patch('aptcas.engines.importlib.import_module', side_effect=ImportError('fixture')) as imp:
        c=capabilities()
        assert c['nupack']['license_disabled'] and not c['nupack']['installed']
        with pytest.raises(EngineUnavailable, match='Disabled'):
            run_engine('ACGT','ACGT','DNA','DNA',Conditions(),'nupack')
        with pytest.raises(EngineUnavailable, match='disabled'):
            nupack_analyze('ACGT','ACGT','DNA','DNA',Conditions())
        assert all(x.args != ('nupack',) for x in imp.call_args_list)

def test_legacy_nupack_configs_fail_explicitly():
    c=defaults('Synthetic 42 nt');c['backend']='nupack'
    for fn in (lambda:screen(c),lambda:BatchPlan(c,'reference')):
        with pytest.raises(ValueError,match='Disabled in RC3'):fn()
