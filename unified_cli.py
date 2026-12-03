"""Reproduce a bounded design run from a project JSON (schema v0.6)."""
import argparse
import json
import sys
from pathlib import Path
from aptcas import __version__, DISPLAY_VERSION
from aptcas.unified import defaults, screen, migrate_v05
from aptcas.unified_export import bundle
from aptcas.provenance import atomic_write


def main(argv=None):
    p=argparse.ArgumentParser(description=f'AptCas Design Lab {DISPLAY_VERSION}: conditional model / sequence design',
        epilog='CLI is a bounded run: exceeding max_generated or max_engine_jobs fails explicitly. Use desktop continuation for larger jobs. Missing results are NA, not zero.')
    p.add_argument('--version',action='version',version=__version__)
    p.add_argument('--config',type=Path);p.add_argument('--preset',choices=['ATP 27 nt','Synthetic 42 nt','Synthetic 47 nt'])
    p.add_argument('--mode',choices=['reference','variants','offset'],default='reference')
    p.add_argument('--window',type=int,nargs=2,metavar=('START','LENGTH'))
    p.add_argument('--out',type=Path,required=True);p.add_argument('--selected')
    p.add_argument('--strict-engine',action='store_true',help='Return exit 2 if any requested external-engine calculation fails; retain the diagnostic report.')
    args=p.parse_args(argv)
    if bool(args.config)==bool(args.preset):p.error('Provide exactly one of --config or --preset.')
    try:
        c=json.loads(args.config.read_text(encoding='utf-8-sig')) if args.config else defaults(args.preset)
        if isinstance(c,dict) and c.get('schema')=='AptCas.SmallMolecule.v0.5':c=migrate_v05(c)
        r=screen(c,args.mode,tuple(args.window) if args.window else None)
        if args.selected and not any(q['candidate']==args.selected for q in r['candidates']):
            raise ValueError('Selected candidate ID not found in this run.')
        atomic_write(args.out,bundle(r,args.selected))
    except (ValueError, OSError, TypeError) as exc:
        print(f'ERROR: {exc}',file=sys.stderr);return 1
    q=r['provenance'];print('MODEL ONLY:',len(r['candidates']),'candidates; output:',args.out)
    print('Model-computable:',q['model_computable'],'; affinity available:',q['affinity_available'])
    if q['external_engine_failed']:
        print(f'WARNING: {q["external_engine_failed"]} external-engine failures. Inspect engine_status; NA is not zero.',file=sys.stderr)
        if args.strict_engine:return 2
    return 0

if __name__=='__main__':sys.exit(main())
