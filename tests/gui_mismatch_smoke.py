"""Real Tk smoke for flexible mismatch controls (xvfb-run)."""
import sys,time
from pathlib import Path
from unittest.mock import patch
from PIL import ImageGrab
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from studio_lab import StudioApp
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
app=StudioApp();app.geometry('1400x850+5+5');app.update();errors=[]
def settle():
    app.update();time.sleep(.3);app.update()
def wait():
    end=time.monotonic()+45
    while app.busy and time.monotonic()<end:app.update();time.sleep(.03)
    assert not app.busy;settle()
with patch('studio_lab.messagebox.showerror',side_effect=lambda *a,**k:errors.append(a)),patch('studio_lab.messagebox.showinfo',return_value=None):
    app.preset_var.set('Synthetic 42 nt');app.preset()
    app.vars['length_min'][0].set('20');app.vars['length_max'][0].set('20')
    app.vars['backend'][0].set('none')
    app.run('reference');wait();assert not errors,errors
    app.adopt();settle();cv=app.base_canvas;x=lambda pos:int(app.left+(pos-.5)*app.cell)
    cv.event_generate('<ButtonPress-1>',x=x(5),y=35);cv.event_generate('<B1-Motion>',x=x(10),y=35);cv.event_generate('<ButtonRelease-1>',x=x(10),y=35)
    app.svars['ins_enabled'].set(False);app.svars['del_enabled'].set(False);app.svars['max_substitutions'].set('4');settle()
    assert app.region==set(range(5,11));assert '候选 1909 条' in app.preview_label.get(),app.preview_label.get()
    app.svars['substitution_mode'].set('恰好N个');settle();assert '候选 1216 条' in app.preview_label.get(),app.preview_label.get()
    app.svars['max_consecutive_substitutions'].set('2');settle();assert '候选 487 条' in app.preview_label.get(),app.preview_label.get()
    ImageGrab.grab(bbox=(app.winfo_rootx(),app.winfo_rooty(),app.winfo_rootx()+app.winfo_width(),app.winfo_rooty()+app.winfo_height())).save(out/'v072_mismatch.png')
    app.svars['batch_size'].set('100');app.start_studio();wait();assert not errors,errors
    assert len(app.result['candidates'])==100;assert app.result['batch']['total']==487;assert app.result['batch']['has_more']
    while app.jobs[app.current_job].has_more:app.next_batch();wait()
    assert app.result['batch']['processed']==487 and not errors,errors
    # Mode and cap remain attached to saved batch snapshots.
    c=app.result['config'];assert c['substitution_mode']=='exact' and c['max_substitutions']==4 and c['max_consecutive_substitutions']==2
app.close_studio();print('PASS: real GUI drag, up-to/exact counts, consecutive limit, 487 candidates across 5 batches')
