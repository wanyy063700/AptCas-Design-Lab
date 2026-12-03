"""Optional Playwright interaction smoke. Normal HTTP navigation; no policy bypass.
Run with an installed Chromium/Chrome and playwright. Report errors honestly.
"""
import argparse,threading,sys,zipfile,hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from nar_browser import make_server

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=ROOT/'qa'/'browser_interaction');p.add_argument('--browser',default=None,help='Path to an already-installed Chromium executable');a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    from playwright.sync_api import sync_playwright
    s=make_server(0);t=threading.Thread(target=s.serve_forever,daemon=True);t.start()
    try:
        with sync_playwright() as pw:
            kwargs={'headless':True,'args':['--no-sandbox']} if sys.platform.startswith('linux') else {'headless':True}
            if a.browser:kwargs['executable_path']=a.browser
            browser=pw.chromium.launch(**kwargs);page=browser.new_page(viewport={'width':1440,'height':1000},accept_downloads=True);errors=[];page.on('pageerror',lambda e:errors.append(str(e)));page.on('dialog',lambda d:d.accept())
            page.goto(f'http://127.0.0.1:{s.server_port}/');page.wait_for_function("document.querySelector('#f_aptamer').value.length===27")
            page.select_option('#example','ATP variants');page.click('#load');page.wait_for_function("document.querySelector('#mode').value==='variants'")
            for k in ['ins_enabled','del_enabled','loop_enabled']:page.uncheck('#f_'+k)
            page.locator('#bases').scroll_into_view_if_needed();a1=page.locator('[data-pos="5"]').bounding_box();b=page.locator('[data-pos="10"]').bounding_box();page.mouse.move(a1['x']+a1['width']/2,a1['y']+10);page.mouse.down();page.mouse.move(b['x']+b['width']/2,b['y']+10,steps=10);page.mouse.up();assert page.input_value('#regionInput')=='5,6,7,8,9,10'
            page.click('#applyRegion');assert page.input_value('#f_sub_positions')=='5,6,7,8,9,10';page.fill('#batchSize','50');page.click('#preview');page.wait_for_function("document.querySelector('#estimate').textContent.includes('154')");page.locator('#designPanel').screenshot(path=str(a.out/'sequence_editor.png'))
            page.click('#run');page.wait_for_function("document.querySelector('#total').textContent==='50'",timeout=90000)
            for n in ['100','150','154']:
                page.click('#next');page.wait_for_function(f"document.querySelector('#total').textContent==='{n}'",timeout=90000)
            assert page.locator('#next').is_disabled();page.locator('#screenPanel').screenshot(path=str(a.out/'history.png'))
            # Select a mismatch (not the reference), then verify inherited operation.
            page.select_option('#editFilter','Mismatch');page.wait_for_function("document.querySelector('#matched').textContent==='18'");page.locator('#rows tr').first.get_by_text('Refine',exact=True).click();page.wait_for_function("document.querySelector('#parentInfo').textContent.includes('sub:')");assert page.input_value('#mode')=='parent'
            page.fill('#regionInput','1,2');page.locator('#regionInput').press('Tab');page.fill('#f_max_substitutions','1');page.click('#preview');page.wait_for_function("document.querySelector('#estimate').textContent.includes('Estimated records: 7')")
            page.click('#run');page.wait_for_function("document.querySelector('#total').textContent==='7'",timeout=90000);assert not errors,errors
            with page.expect_download() as dl:page.click('#downloadAll')
            out=a.out/'history.zip';dl.value.save_as(out)
            with zipfile.ZipFile(out) as z:
                m=json.loads(z.read('manifest.json'));assert all(hashlib.sha256(z.read(k)).hexdigest()==v for k,v in m['sha256'].items())
            browser.close();print('PASS: native browser drag selection, count, continuation, parent selection, export; no page errors.')
    finally:s.shutdown();s.server_close();t.join()
if __name__=='__main__':main()
