"""Actual Tk check of opt-in static English controls and offset calculation."""
import sys,time
from pathlib import Path
from unittest.mock import patch
from PIL import ImageGrab
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from studio_lab import StudioApp
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
a=StudioApp(english_labels=True);a.geometry('1400x850+5+5');a.update()
assert a.nb.tab(0,'text')=='1 Project / target'
a.preset_var.set('ATP 27 nt');a.preset();a.goto(1);a.update()
a.offset_dialog();a.update();assert a.offset_window.title()=='Offset blocker design';assert '404 designs' in a.offset_preview.get();assert a.offset_vars['direction'].get()=='Each end separately'
a.offset_vars['core_min'].set('12');a.offset_vars['core_max'].set('12');a.offset_vars['start_max'].set('2');a.offset_allow_tails.set(True);a.update()
d=a.offset_window;ImageGrab.grab(bbox=(d.winfo_rootx(),d.winfo_rooty(),d.winfo_rootx()+d.winfo_width(),d.winfo_rooty()+d.winfo_height())).save(out/'offset_english_preview.png')
with patch('studio_lab.messagebox.showerror',side_effect=AssertionError('GUI error')):
    a.offset_start();end=time.monotonic()+60
    while a.busy and time.monotonic()<end:a.update();time.sleep(.03)
    assert not a.busy and len(a.result['candidates'])==4
assert a.tree.heading('focus_total_pct','text')=='Total free %'
a.close_studio();print('PASS: English-label preview and 4-record offset run')
