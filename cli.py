from pathlib import Path
import argparse,json
from aptcas.workflow import default_config,analyze,summary_rows,scan_selected
from aptcas.export import result_zip,report_html,csv_bytes

def main():
    p=argparse.ArgumentParser();p.add_argument('--config',type=Path);p.add_argument('--write-demo',type=Path);p.add_argument('--out',type=Path,default=Path('results_v04'));p.add_argument('--visual-only',action='store_true');p.add_argument('--melt',help='Candidate name for actual temperature scan');a=p.parse_args()
    if a.write_demo:a.write_demo.write_text(json.dumps(default_config(),ensure_ascii=False,indent=2),encoding='utf-8');return
    c=json.loads(a.config.read_text(encoding='utf-8')) if a.config else default_config()
    if a.visual_only:c['backend']='none'
    r=analyze(c);a.out.mkdir(parents=True,exist_ok=True)
    m={a.melt:scan_selected(r,a.melt)} if a.melt else None
    (a.out/'MODEL_RESULTS.zip').write_bytes(result_zip(r,m));(a.out/'STRUCTURE_REPORT.html').write_text(report_html(r),encoding='utf-8');(a.out/'candidates.csv').write_bytes(csv_bytes(summary_rows(r)))
    for x in summary_rows(r):print(x['Candidate'],x['Thermo_status'])
if __name__=='__main__':main()
