import argparse
import json
from pathlib import Path
from .engine import benchmark
from .journal import append, read, verify, digest


def main():
    p = argparse.ArgumentParser(prog='aletheia')
    sub = p.add_subparsers(dest='cmd', required=True)
    b = sub.add_parser('benchmark')
    b.add_argument('--seed', type=int, default=0)
    b.add_argument('--bound', type=int, default=9)
    b.add_argument('--budget', type=int, default=100000)
    b.add_argument('--limit', type=int, default=12)
    b.add_argument('--out', type=Path, required=True)
    r = sub.add_parser('record')
    r.add_argument('journal', type=Path)
    r.add_argument('round', type=Path)
    for cmd in ('show', 'verify'):
        s = sub.add_parser(cmd)
        s.add_argument('journal', type=Path)
    a = p.parse_args()
    if a.cmd == 'benchmark':
        report = benchmark(a.seed, a.bound, a.budget, a.limit)
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(report, indent=2)+'\n')
        print(json.dumps({k: report[k] for k in ('selected','train','holdout','baseline_evaluations','candidate_evaluations','selection_evaluations','compute_matched')}, indent=2))
        print('report sha256:', digest(report))
    elif a.cmd == 'record':
        print(json.dumps(append(a.journal, json.loads(a.round.read_text())), indent=2))
    else:
        if not a.journal.is_file():
            p.error('journal does not exist')
        entries = read(a.journal)
        if a.cmd == 'verify':
            print(f'{len(entries)} rounds; {len(verify(entries))} nodes; hash chain valid (not proof verification)')
        else:
            print(json.dumps(entries, indent=2))


if __name__ == '__main__':
    main()
