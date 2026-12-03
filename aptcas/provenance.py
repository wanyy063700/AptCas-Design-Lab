"""Versioned, machine-readable provenance for model outputs, not empirical data."""
from collections import Counter
from contextlib import contextmanager
from importlib.metadata import version, PackageNotFoundError
import hashlib
import json
import platform
import sys
from pathlib import Path
from tempfile import NamedTemporaryFile
from . import __version__


def fingerprint(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, ensure_ascii=False,
        separators=(',', ':'), allow_nan=False).encode('utf-8')).hexdigest()


def candidate_key(config, record):
    """Design fingerprint; old display IDs remain unchanged and are batch-local."""
    keys = ('start1', 'end1', 'reference_B', 'blocker', 'operation', 'tail_5', 'tail_3',
            'parent_candidate', 'parent_blocker', 'selected_reference_B_positions')
    return fingerprint({'aptamer': config['aptamer'], 'a_material': config['a_material'],
        'b_material': config['b_material'], **{k: record.get(k) for k in keys}})


def environment():
    deps = {}
    for name in ('numpy', 'scipy', 'biopython', 'matplotlib', 'ViennaRNA', 'nupack'):
        try: deps[name] = version(name)
        except PackageNotFoundError: deps[name] = None
    return dict(version=__version__, python=sys.version, platform=platform.platform(), dependencies=deps)


def attach_provenance(result):
    c = result['config']; rows = result['candidates']
    for r in rows:
        r['design_sha256'] = candidate_key(c, r)
    external = c['backend'] in ('vienna', 'nupack')
    failed = sum(str(r.get('engine_status', '')).startswith('NA:') for r in rows) if external else 0
    completed = sum(str(r.get('engine_status', '')).startswith('COMPUTED ') for r in rows) if external else 0
    result['provenance'] = dict(**environment(), config_schema=c.get('schema'),
        config_sha256=fingerprint(c), requested_backend=c['backend'],
        candidate_count=len(rows), unique_blocker_sequences=len({r['blocker'] for r in rows}),
        engine_status_counts=dict(Counter(r.get('engine_status', 'NA') for r in rows)),
        external_engine_completed=completed, external_engine_failed=failed,
        affinity_available=sum(r.get('KdB_nM') is not None for r in rows),
        model_computable=sum(r.get('focus_total_pct') is not None for r in rows),
        source_counts=dict(Counter(r.get('KdB_source', 'NA') for r in rows)),
        scope='Conditional model, not experimental validation')
    return result


def file_manifest(files, **extra):
    return dict(**environment(), **extra,
        sha256={name: hashlib.sha256(data).hexdigest() for name, data in files.items()})


@contextmanager
def atomic_path(path):
    """Stage in the destination directory and replace only on success."""
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, prefix='.' + path.name + '.', delete=False) as f:
        temp = Path(f.name)
    try:
        yield temp
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)


def atomic_write(path, data):
    """Do not replace a valid export with a partially written one."""
    with atomic_path(path) as temp: temp.write_bytes(data)
