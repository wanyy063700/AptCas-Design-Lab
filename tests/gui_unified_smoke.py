"""Actual Tk workflow; run with xvfb-run on Linux or in a desktop session."""
import io, json, time, zipfile, tempfile, sys
from pathlib import Path
from unittest.mock import patch
from PIL import ImageGrab
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from unified_lab import UnifiedApp
from aptcas.unified import defaults

out=Path(sys.argv[1] if len(sys.argv)>1 else 'examples');out.mkdir(parents=True,exist_ok=True)
app=UnifiedApp();app.update();app.geometry('1400x850+5+5');app.update()
def wait():
    end=time.monotonic()+45
    while app.busy and time.monotonic()<end:app.update();time.sleep(.02)
    assert not app.busy,'GUI job timed out'
    app.update();time.sleep(.2);app.update()
def shot(name):
    app.update();time.sleep(.3);app.update()
    ImageGrab.grab(bbox=(app.winfo_rootx(),app.winfo_rooty(),app.winfo_rootx()+app.winfo_width(),app.winfo_rooty()+app.winfo_height())).save(out/name)
errors=[]
with patch('unified_lab.messagebox.showerror',side_effect=lambda *a,**k:errors.append(a)),patch('unified_lab.messagebox.showinfo',return_value=None):
    app.preset_var.set('Synthetic 47 nt');app.preset();shot('v06_project.png')
    app.goto(1);shot('v06_variants_setup.png');app.goto(2);shot('v06_conditions.png')
    app.run('reference');wait();assert not errors,errors
    assert len(app.result['candidates'])==259 and app.result['mode']=='reference'
    app.tree.selection_set('W005_L09_REF');app.select();app.update();shot('v06_results.png')
    app.details_nb.select(1);shot('v06_release.png');app.details_nb.select(2);shot('v06_structure.png')
    app.adopt();assert app.window==(5,9);app.run('variants',True);wait();assert not errors,errors;assert len(app.result['candidates'])==69
    assert app.result['mode']=='variants'
    insertion=next(r for r in app.result['candidates'] if r['edit_type']=='Insertion');app.tree.selection_set(insertion['candidate']);app.select();app.details_nb.select(2);shot('v06_insertion_structure.png')
    # User-supplied hypothetical Kd must be marked as assumed, not measured.
    with patch('unified_lab.simpledialog.askfloat',return_value=2.5),patch('unified_lab.simpledialog.askstring',return_value='GUI test hypothesis'),patch('unified_lab.messagebox.askyesno',return_value=False):app.user_kd();wait()
    assert app.selected()['KdB_source'].startswith('USER_SUPPLIED_ASSUMED')
    app.scan('salt');wait();assert any(k.endswith('_salt') for k in app.scans)
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)/'export.zip'
        with patch('unified_lab.filedialog.asksaveasfilename',return_value=str(p)):app.export();wait()
        assert p.exists();z=zipfile.ZipFile(p);assert z.testzip() is None;assert 'Table_S2_Candidate_Design_and_Filter_MODEL.csv' in z.namelist()
    app.back_ref();assert len(app.result['candidates'])==259
    # Blank custom project: no leakage of PublicExample affinity.
    app.preset_var.set('自定义项目');app.preset();assert app.vars['target_kd'][0].get()=='' and app.result is None
    assert not errors,errors
app.destroy();print('GUI workflow PASS: presets, reference scan, result selection, 69 variants, assumed Kd, salt scan, ZIP export, reset')
