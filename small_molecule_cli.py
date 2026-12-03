"""Batch entry point for 0.5 small-molecule model, separate from original cli.py."""
import argparse,json
from pathlib import Path
from aptcas.small_molecule import defaults,screen,salt_scan,selected_melt
from aptcas.small_export import bundle,summary
from aptcas.export import csv_bytes

def main():
    p=argparse.ArgumentParser();p.add_argument('--config',type=Path);p.add_argument('--write-demo',type=Path);p.add_argument('--out',type=Path,default=Path('small_results_v05'));p.add_argument('--selected',help='candidate ID for SVG/report');p.add_argument('--salt-scan',action='store_true');p.add_argument('--melt',action='store_true');a=p.parse_args()
    if a.write_demo:a.write_demo.write_text(json.dumps(defaults(),ensure_ascii=False,indent=2),encoding='utf-8');return
    c=json.loads(a.config.read_text(encoding='utf-8-sig')) if a.config else defaults()
    r=screen(c,lambda i,n,name:print(f'{i}/{n} {name}') if i%50==0 or i==n else None);a.out.mkdir(parents=True,exist_ok=True)
    selected=a.selected or r['candidates'][0]['candidate'];assert any(x['candidate']==selected for x in r['candidates']), 'Unknown selected candidate'
    scans={selected:salt_scan(r,selected)} if a.salt_scan else {};melts={selected:selected_melt(r,selected)} if a.melt else {}
    (a.out/'AptCas_v05_SmallMolecule_MODEL_RESULTS.zip').write_bytes(bundle(r,selected,scans,melts));(a.out/'Candidate_summary_MODEL.csv').write_bytes(csv_bytes(summary(r)))
    print('MODEL ONLY; wrote',a.out.resolve())
if __name__=='__main__':main()
