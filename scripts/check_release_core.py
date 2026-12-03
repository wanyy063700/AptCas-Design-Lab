"""Verify exact RC5 Python core bytes with platform-independent path keys."""
from pathlib import Path
import hashlib,json
root=Path(__file__).resolve().parents[1]
expected=json.loads((root/'RC5_CORE_SHA256.json').read_text(encoding='utf-8'))
actual={p.relative_to(root).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in (root/'aptcas').glob('*.py')}
if actual!=expected:
    raise SystemExit('Core differs: '+', '.join(k for k in sorted(set(actual)|set(expected)) if actual.get(k)!=expected.get(k)))
print(f'PASS: {len(actual)} RC5 core source files verified')
