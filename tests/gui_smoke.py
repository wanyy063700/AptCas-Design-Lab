"""Run explicitly under a display/Xvfb. Does not run external thermodynamic engines."""
from pathlib import Path
import json
from unittest.mock import patch
from PIL import ImageGrab
from legacy_desktop import App
from aptcas.workflow import default_config,analyze
from aptcas.export import result_zip
out=Path(__file__).resolve().parents[1]/'examples'
app=App();app.update()
c=default_config();c['backend']='none';app.set_config(c);got=app.get_config();assert got['backend']=='none' and got['a_start1']==4
r=analyze(c);app.show_result(r);app.update();app.tree.selection_set('B_bulge_2');app.select();app.update()
assert app.selected()['name']=='B_bulge_2';assert len(app.canvas.find_all())>20
app.copy_b();assert app.clipboard_get()==app.selected()['sequence_B_5to3']
ImageGrab.grab(bbox=(app.winfo_rootx(),app.winfo_rooty(),app.winfo_rootx()+app.winfo_width(),app.winfo_rooty()+app.winfo_height())).save(out/'desktop_v04_designed_bulge.png')
app.tree.selection_set('Asymmetric_loop');app.select();app.update()
ImageGrab.grab(bbox=(app.winfo_rootx(),app.winfo_rooty(),app.winfo_rootx()+app.winfo_width(),app.winfo_rooty()+app.winfo_height())).save(out/'desktop_v04_internal_loop.png')
# Explicit state preservation: editing widget does not alter already generated result.
app.vars['conditions.celsius'][0].set('25');assert app.result['config']['conditions']['celsius']==37
# Change view with no predicted results: explanatory status, no fake plot.
app.view.set('预测AB');app.draw();app.update();assert app.current_structure() is None
app.view.set('设计结构')
# RNA demo and Cas setup.
app.demo.set('RNA');app.load_demo();rc=app.get_config();rc['backend']='none';rr=analyze(rc);app.show_result(rr);app.update();assert rc['a_material']=='RNA'
# Fixed guide + indel target layout.
app.demo.set('DNA');app.load_demo();app.cas_defaults();assert app.get_config()['spacer_length']==20
# Protein scenario with measured Kd only for REF, render time curve.
c=default_config();c.update(backend='none',mechanism='protein_competition',measured_kdb_nM=10.,measured_kdb_candidate='REF',kd_source='DEMO_ASSUMPTION_NOT_MEASURED',protein_kd_nM=1.,enable_kinetics=True,kon_b=1e5,kon_p=1e5)
r=analyze(c);app.set_config(c);app.show_result(r);app.tree.selection_set('REF');app.select();app.update();assert app.plot_canvas is not None
with patch('legacy_desktop.filedialog.asksaveasfilename',return_value=str(out/'GUI_EXPORT_MODEL.zip')):app.export()
assert (out/'GUI_EXPORT_MODEL.zip').stat().st_size>1000
with patch('legacy_desktop.filedialog.asksaveasfilename',return_value=str(out/'GUI_config_v04.json')):app.save()
assert json.loads((out/'GUI_config_v04.json').read_text())['protein_kd_nM']==1.
app.destroy();print('GUI SMOKE PASS: canvas, red bulge/internal loop, copy, snapshot, no-engine state, RNA demo, conditional time plot, ZIP/config export.')
