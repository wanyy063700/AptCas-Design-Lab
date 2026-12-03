"""Verify V1.0 core against the immutable RC5 baseline (version-only change)."""
from pathlib import Path
import hashlib,json
root=Path(__file__).resolve().parents[1]
expected=json.loads((root/'RC5_CORE_SHA256.json').read_text(encoding='utf-8'))
actual={p.relative_to(root).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in (root/'aptcas').glob('*.py')}
key='aptcas/__init__.py'
current=(root/key).read_bytes()
old_version=b'__version__ = "1.0.0rc5"\nDISPLAY_VERSION = "1.0 RC5"'
new_version=b'__version__ = "1.0.0"\nDISPLAY_VERSION = "1.0.0"'
if current.count(new_version)!=1:
    raise SystemExit('Unexpected V1.0 version metadata')
actual[key]=hashlib.sha256(current.replace(new_version,old_version,1)).hexdigest()
if actual!=expected:
    raise SystemExit('Core differs beyond version metadata: '+', '.join(k for k in sorted(set(actual)|set(expected)) if actual.get(k)!=expected.get(k)))
print(f'PASS: {len(actual)-1} unchanged RC5 core modules and one version-only module verified')
