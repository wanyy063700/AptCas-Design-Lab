"""Real Tk smoke: run via xvfb-run -a python tests/gui_studio_smoke.py <output-dir>."""
import sys,time,tempfile,zipfile,json
from pathlib import Path
from unittest.mock import patch
from PIL import ImageGrab
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from studio_lab import StudioApp
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
app=StudioApp();app.geometry('1400x850+5+5');app.update()
errors=[]
def wait():
    end=time.monotonic()+45
    while app.busy and time.monotonic()<end:app.update();time.sleep(.03)
    assert not app.busy,'GUI timeout';app.update();time.sleep(.3);app.update()
def shot(n):
    app.update();time.sleep(.2);app.update();ImageGrab.grab(bbox=(app.winfo_rootx(),app.winfo_rooty(),app.winfo_rootx()+app.winfo_width(),app.winfo_rooty()+app.winfo_height())).save(out/n)
with patch('studio_lab.messagebox.showerror',side_effect=lambda *a,**k:errors.append(a)),patch('studio_lab.messagebox.showinfo',return_value=None):
    app.preset_var.set('Synthetic 47 nt');app.preset();app.vars['length_min'][0].set('20');app.vars['length_max'][0].set('20');app.run('reference');wait();assert not errors,errors
    assert len(app.result['candidates'])==28
    reference=app.selected()['candidate'];app.adopt();app.update();assert app.nb.index(app.nb.select())==3 and app.details_nb.index(app.details_nb.select())==5
    cv=app.base_canvas;assert cv.winfo_viewable();app.update();x=lambda pos:int(app.left+(pos-.5)*app.cell)
    cv.event_generate('<ButtonPress-1>',x=x(5),y=35);cv.event_generate('<B1-Motion>',x=x(8),y=35);cv.event_generate('<ButtonRelease-1>',x=x(8),y=35);app.update();time.sleep(.3);app.update()
    assert app.region=={5,6,7,8},app.region;assert '候选 29 条' in app.preview_label.get(),app.preview_label.get();shot('v07_drag_selection.png')
    # Shift+drag appends a disjoint range, then reselect original range.
    cv.event_generate('<ButtonPress-1>',x=x(12),y=35,state=1);cv.event_generate('<B1-Motion>',x=x(13),y=35,state=257);cv.event_generate('<ButtonRelease-1>',x=x(13),y=35,state=1);app.update();assert app.region=={5,6,7,8,12,13},app.region
    cv.event_generate('<ButtonPress-1>',x=x(5),y=35);cv.event_generate('<B1-Motion>',x=x(8),y=35);cv.event_generate('<ButtonRelease-1>',x=x(8),y=35);app.update()
    app.svars['batch_size'].set('10');app.svars['extension_3'].set('AG');app.update();time.sleep(.3);app.update();shot('v07_batch_preview.png')
    app.start_studio();wait();assert not errors,errors;assert len(app.result['candidates'])==10 and app.result['batch']['has_more'];assert app.nb.index(app.nb.select())==3
    assert all(q['blocker'].endswith('AG') for q in app.result['candidates']);app.next_batch();wait();app.next_batch();wait();assert not errors,errors
    assert len(app.history)==4 and app.result['batch']['processed']==29 and app.more_button.instate(['disabled']);shot('v07_history_results.png')
    app.show_history(1);assert len(app.result['candidates'])==10;assert app.batch_status.get().startswith('本任务已计算 29/29')
    # Optimize an already modified candidate, preserving the previous operation.
    row=next(q for q in app.result['candidates'] if q['operation']!='reference');app.tree.selection_set(row['candidate']);app.select();app.adopt();app.svars['extension_3'].set('AGTC');app.start_studio(True);wait();assert app.result['candidates'][0]['operation']==row['operation'];assert app.result['candidates'][0]['blocker'].endswith('AGTC')
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)/'all.zip'
        with patch('studio_lab.filedialog.asksaveasfilename',return_value=str(path)):app.export_history();wait()
        with zipfile.ZipFile(path) as z:
            assert z.testzip() is None;assert len([n for n in z.namelist() if n.startswith('batches/')])==5;assert 'Batch_status.json' in z.namelist()
    app.back_ref();assert len(app.result['candidates'])==28
assert not errors,errors
app.close_studio();print('PASS: in-page real mouse drag/shift, exact count, 3 batches, retained parent edits, tails, historical records and export')
