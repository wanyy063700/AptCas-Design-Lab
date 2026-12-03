"""Real Tk smoke: open the offset dialog, calculate, continue, refine, export."""
import sys,time,zipfile,json
from pathlib import Path
from unittest.mock import patch
from PIL import ImageGrab
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from studio_lab import StudioApp
from aptcas.unified_export import bundle
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
app=StudioApp();app.geometry('1400x850+5+5');app.update();errors=[]
def settle():
    app.update();time.sleep(.3);app.update()
def wait():
    end=time.monotonic()+60
    while app.busy and time.monotonic()<end:app.update();time.sleep(.03)
    assert not app.busy;settle();assert not errors,errors
def shot(widget,path):
    settle();ImageGrab.grab(bbox=(widget.winfo_rootx(),widget.winfo_rooty(),widget.winfo_rootx()+widget.winfo_width(),widget.winfo_rooty()+widget.winfo_height())).save(out/path)
with patch('studio_lab.messagebox.showerror',side_effect=lambda *a,**k:errors.append(a)),patch('studio_lab.messagebox.showinfo',return_value=None):
    app.preset_var.set('Synthetic 42 nt');app.preset();app.goto(1);settle()
    app.offset_dialog();settle();assert '899' in app.offset_preview.get() and '9.8%' in app.offset_preview.get(),app.offset_preview.get()
    app.offset_allow_tails.set(True);shot(app.offset_window,'v073_offset_dialog.png')
    app.offset_vars['core_min'].set('12');app.offset_vars['core_max'].set('14');app.offset_vars['start_max'].set('4');app.offset_calc_vars['batch_size'].set('10');settle();assert '24 条' in app.offset_preview.get()
    app.offset_start();wait();assert app.result['mode']=='offset' and len(app.result['candidates'])==10
    assert app.result['config']['goal_total_pct']==90 and app.result['batch']['total']==24
    app.details_nb.select(app.details_nb.tabs()[-1]);shot(app,'v073_tradeoff.png')
    app.next_batch();wait();app.next_batch();wait();assert app.result['batch']['processed']==24 and not app.result['batch']['has_more']
    r=app.selected();assert r['tail_5_nt']+r['tail_3_nt']==24-r['core_length'];app.adopt();settle();assert app.svars['extension_5'].get()==r['tail_5'] and app.svars['extension_3'].get()==r['tail_3']
    app.start_studio(True);wait();assert app.result['candidates'][0]['blocker']==r['blocker'];assert app.result['candidates'][0]['offset_note']
    app.show_history(0);settle();assert app.result['mode']=='offset';app.offset_dialog(True);settle();assert app.offset_vars['core_min'].get()=='12';app.offset_window.destroy()
    p=out/'v073_gui_export.zip'
    with patch('studio_lab.filedialog.asksaveasfilename',return_value=str(p)):app.export_history();wait()
    with zipfile.ZipFile(p) as z:assert z.testzip() is None and len([k for k in z.namelist() if k.startswith('batches/')])==4
app.close_studio();print('PASS: offset dialog, count, local reference, tradeoff, 3 batches, tail preservation, history and export')
