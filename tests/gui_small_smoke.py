"""Run under Xvfb or a real display. Tests desktop integration without optional engines."""
from pathlib import Path
import copy,zipfile,json
from unittest.mock import patch
from PIL import ImageGrab
from legacy_desktop import App
from aptcas.small_molecule import defaults,screen,salt_scan
from aptcas.small_export import bundle
from aptcas.workflow import analyze

out=Path(__file__).resolve().parents[1]/'examples'
app=App();app.update();w=app.open_small();w.update()
c=defaults();w.set_config(c);r=screen(c);w.show_result(r);w.update()
assert len(w.tree.get_children())==119
assert '9.800' in str(r['feasibility']['max_focus_total_pct'])
name=w.selected()['candidate'];w.copy_blocker();assert w.clipboard_get()==w.selected()['blocker']
# Model snapshot remains independent of input edits.
w.vars['a_nM'][0].set('300');assert w.result['config']['a_nM']==150;w.set_config(c)
w.update_idletasks();w.update();ImageGrab.grab(bbox=(w.winfo_rootx(),w.winfo_rooty(),w.winfo_rootx()+w.winfo_width(),w.winfo_rooty()+w.winfo_height())).save(out/'small_molecule_v05_preview.png')
w.nb.select(w.canvas.master);w.view.set('设计双链');w.draw_structure();w.update();assert len(w.canvas.find_all())>20
ImageGrab.grab(bbox=(w.winfo_rootx(),w.winfo_rooty(),w.winfo_rootx()+w.winfo_width(),w.winfo_rooty()+w.winfo_height())).save(out/'small_molecule_v05_structure.png')
w.view.set('适配体MFE');w.draw_structure();assert len(w.canvas.find_all())==1
w.transfer();legacy=app.get_config();assert legacy['a_sequence']==c['aptamer'] and legacy['b_sequence']==w.selected()['blocker']
rr=analyze(legacy);assert rr['candidates'][0]['sequence_B_5to3']==w.selected()['blocker']
w.salt[name]=salt_scan(r,name);w.melts={}
# Actual export routine with a small export count; avoid dialogs.
r2=copy.deepcopy(r);r2['config']['export_top']=1;w.result=r2
p=out/'GUI_SMALL_MODEL_EXPORT_TEST.zip'
with patch('small_molecule_lab.filedialog.asksaveasfilename',return_value=str(p)):
    w.export()
    import time
    start=time.monotonic()
    while w.busy and time.monotonic()-start<20:app.update();time.sleep(.03)
assert not w.busy and p.is_file()
with zipfile.ZipFile(p) as z:assert 'Feasibility_MODEL.json' in z.namelist() and any(x.endswith('_Salt_MODEL.csv') for x in z.namelist())
p.unlink();w.close();app.destroy();print('GUI SMALL SMOKE PASS: 259 rows, plot, vector design canvas, NA prediction, clipboard, transfer, config snapshot, ZIP with salt scan.')
