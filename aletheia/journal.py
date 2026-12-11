"""Hash-chained, append-only logical journal; single writer, atomic replacement."""
import json
import hashlib
import os
import tempfile
from pathlib import Path

STATUSES = {'hypothesis', 'refuted', 'finite_tested', 'proof_written', 'formal_verified', 'known_result'}
KINDS = {'definition', 'operator', 'structure', 'invariant', 'conjecture', 'theorem', 'counterexample', 'evidence'}


def digest(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()).hexdigest()


def validate(round_, known):
    for field in ('question', 'theory', 'baseline', 'next_question'):
        if not isinstance(round_.get(field), str) or not round_[field].strip():
            raise ValueError(f'missing {field}')
    nodes = round_.get('nodes', [])
    ids = [n['id'] for n in nodes]
    if len(set(ids)) != len(ids) or set(ids) & known.keys():
        raise ValueError('duplicate node ID; revisions need new IDs')
    all_nodes = {**known, **{n['id']: n for n in nodes}}
    for n in nodes:
        if not n['id'] or n['kind'] not in KINDS or n['status'] not in STATUSES or not n.get('statement'):
            raise ValueError('invalid node')
        if n['status'] != 'hypothesis' and not n.get('evidence'):
            raise ValueError('non-hypothesis requires evidence')
        if n['status'] == 'formal_verified':
            raise ValueError('no formal verifier adapter configured; cannot certify')
    for edge in round_.get('edges', []):
        refs = [*edge['premises'], edge['conclusion']]
        if not all(x in all_nodes for x in refs) or edge['status'] not in STATUSES or 'assumptions' not in edge:
            raise ValueError('invalid hyperedge')
        if edge['status'] == 'formal_verified':
            raise ValueError('no formal verifier adapter configured')
        if edge['status'] != 'hypothesis' and not edge.get('evidence'):
            raise ValueError('non-hypothesis edge requires evidence')
    return all_nodes


def verify(entries):
    known, previous = {}, 'GENESIS'
    for index, entry in enumerate(entries):
        payload = {'index': index, 'previous': previous, 'round': entry['round']}
        if any(entry.get(k) != v for k,v in payload.items()) or entry.get('hash') != digest(payload):
            raise ValueError(f'invalid chain at entry {index}')
        known = validate(entry['round'], known)
        previous = entry['hash']
    return known


def read(path):
    path = Path(path)
    entries = json.loads(path.read_text()) if path.exists() else []
    if not isinstance(entries, list):
        raise ValueError('journal must be a list')
    verify(entries)
    return entries


def append(path, round_):
    path = Path(path)
    entries = read(path)
    validate(round_, verify(entries))
    payload = {'index': len(entries), 'previous': entries[-1]['hash'] if entries else 'GENESIS', 'round': round_}
    entries.append({**payload, 'hash': digest(payload)})
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=path.parent)
    try:
        with os.fdopen(fd, 'w') as out:
            json.dump(entries, out, indent=2, allow_nan=False)
            out.write('\n')
            out.flush()
            os.fsync(out.fileno())
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)
    return entries[-1]
