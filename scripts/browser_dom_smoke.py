"""Offline DOM interaction test: canned HTTP payloads; does not use a network endpoint.
Separate from native navigation test; no policy changes. Real JS event handlers run in Chromium.
"""
import argparse, json,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from nar_browser import PAGE,example
from browser_studio import StudioSession
from aptcas.engines import capabilities

def main():
    p=argparse.ArgumentParser();p.add_argument('--browser',required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    from playwright.sync_api import sync_playwright
    # Generate real response fixtures using the adapter, not fabricated candidate results.
    c=example('ATP variants');c.update(sub_positions='5,6,7,8,9,10',ins_enabled=False,del_enabled=False,loop_enabled=False)
    q=dict(config=c,mode='variants',window=[1,12],batch_size=50);s=StudioSession()
    try:
        empty=s.state();p1=s.preview(q);first=s.start(q);r1=s.results({'job':first['batch']['job']});loc=next(x for x in r1['rows'] if x['edit_type']=='Mismatch');detail=s.detail(dict(batch=loc['batch_id'],index=loc['row_index']));d2=s.next();r2=s.results({'job':first['batch']['job']})
        # state() returns mutable job objects; serialize copies from each checkpoint for deterministic fixtures.
        first['state']['jobs'][0]['processed']=50;first['state']['jobs'][0]['batch_ids']=[first['batch']['id']]
        fixture=dict(info=dict(examples=['ATP offset','ATP variants'],capabilities=capabilities()),examples={'ATP offset':example('ATP offset'),'ATP variants':example('ATP variants')},state=empty,preview=p1,start=first,results=[r1,r2],next=d2,detail=detail)
        with sync_playwright() as pw:
            browser=pw.chromium.launch(executable_path=a.browser,headless=True,args=['--no-sandbox']);page=browser.new_page(viewport={'width':1440,'height':1000});errors=[];page.on('pageerror',lambda e:errors.append(str(e)))
            # Offline UI-only: replace fetch before inserting markup. No local network access attempted.
            page.evaluate('''(f)=>{window.__calls=[];window.__fixture=f;window.__stage=0;window.fetch=async (path,options)=>{let q=options?JSON.parse(options.body):null;window.__calls.push({path,q});let x;if(path==='/info')x=f.info;else if(path.startsWith('/example?'))x=f.examples[decodeURIComponent(path.split('=')[1])];else if(path==='/state')x=f.state;else if(path==='/preview')x=f.preview;else if(path==='/start'){x=f.start;window.__stage=0}else if(path==='/next'){x=f.next;window.__stage=1}else if(path==='/results')x=f.results[window.__stage];else if(path==='/detail')x=f.detail;else throw Error('Unexpected fixture route '+path);return new Response(JSON.stringify(x),{status:200,headers:{'Content-Type':'application/json'}})}}''',fixture)
            page.set_content(PAGE.replace('TOKEN','OFFLINE_TEST'));page.wait_for_function("document.querySelector('#f_aptamer').value.length===27");page.select_option('#example','ATP variants');page.click('#load');page.wait_for_function("document.querySelector('#mode').value==='variants' && document.querySelectorAll('#bases .base').length===12")
            for k in ['ins_enabled','del_enabled','loop_enabled']:page.uncheck('#f_'+k)
            page.locator('#bases').scroll_into_view_if_needed();aa=page.locator('[data-pos="5"]').bounding_box();bb=page.locator('[data-pos="10"]').bounding_box();page.mouse.move(aa['x']+aa['width']/2,aa['y']+10);page.mouse.down();page.mouse.move(bb['x']+bb['width']/2,bb['y']+10,steps=10);page.mouse.up();assert page.input_value('#regionInput')=='5,6,7,8,9,10',page.input_value('#regionInput')
            page.click('#applyRegion');assert page.input_value('#f_sub_positions')=='5,6,7,8,9,10';page.fill('#batchSize','50');page.click('#preview');page.wait_for_function("document.querySelector('#estimate').textContent.includes('154')")
            request=page.evaluate("window.__calls.findLast(x=>x.path==='/preview').q");assert request['config']['sub_positions']=='5,6,7,8,9,10' and request['config']['max_substitutions']==2 and not request['config']['ins_enabled'] and request['window']==[1,12]
            page.locator('#designPanel').screenshot(path=str(a.out/'sequence_editor_OFFLINE.png'))
            page.click('#run');page.wait_for_function("document.querySelector('#total').textContent==='50'");page.click('#next');page.wait_for_function("document.querySelector('#total').textContent==='100'");page.locator('#screenPanel').screenshot(path=str(a.out/'batch_history_OFFLINE.png'))
            page.locator('#rows tr').filter(has_text='Mismatch').first.get_by_text('Refine',exact=True).click();page.wait_for_function("document.querySelector('#mode').value==='parent' && document.querySelector('#parentInfo').textContent.includes('sub:')");page.locator('#parentPanel').screenshot(path=str(a.out/'parent_OFFLINE.png'))
            assert not errors,errors;browser.close();print('PASS: offline DOM (real browser events, actual adapter-generated response fixtures); drag selection, applied edit settings, count display, next-batch control, parent selection. Not native HTTP navigation.')
    finally:s.close()
if __name__=='__main__':main()
