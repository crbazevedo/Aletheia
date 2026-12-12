"""M10: family-disjoint proof-plan transfer on a frozen Lean Core corpus.

This runner executes only the versioned, trusted corpus. It is not a sandbox
for arbitrary Lean input. The proof runner receives statements, not target names.
"""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
from time import monotonic
import argparse
import json
import os
import re
import shutil
import subprocess

ROOT = Path(__file__).resolve().parent.parent
CORPUS = ROOT / 'benchmarks/m10/corpus.json'
HEARTBEATS = 20000
BUDGET = 120
TIMEOUT = 20
ALLOWED_AXIOMS = frozenset(('propext', 'Quot.sound', 'Classical.choice'))
PLANS = ('rfl', 'simp', 'ac', 'omega', 'decide', 'cases_one', 'cases_all',
         'cases_simp', 'induct', 'induct_split', 'simp_omega', 'split_omega')
BASE = {
    'Bool': ('Bool.and', 'Bool.or', 'Bool.not'),
    'Option': ('Option.bind', 'Option.or'),
    'List': ('List.map_nil', 'List.map_cons', 'List.nil_append', 'List.cons_append',
             'List.length_nil', 'List.length_cons', 'List.foldr_nil',
             'List.foldr_cons', 'List.filter_nil', 'List.filter_cons',
             'Function.comp', 'id', 'Bool.and', 'if_pos', 'if_neg'),
    'Nat': ('Nat.add_assoc', 'Nat.add_comm', 'Nat.add_left_comm', 'Nat.mul_assoc',
            'Nat.mul_comm', 'Nat.mul_left_comm', 'Nat.min_def', 'Nat.max_def',
            'if_pos', 'if_neg'),
}
DOMAIN_FIRST = {'List': ('induct', 'induct_split', 'simp'),
                'Nat': ('omega', 'ac', 'simp_omega', 'split_omega')}
METHODS = ('direct', 'conventional', 'learned', 'domain')
HEADER = 'import Lean\nset_option autoImplicit false\nset_option maxHeartbeats 20000\n'


@dataclass(frozen=True)
class Task:
    id: str
    family: str
    binders: str
    goal: str
    variables: tuple


def fingerprint(entry):
    # The fixed corpus uses canonical binder groups and lambda binder names.
    # Normalize the explicit theorem binders and whitespace, not arbitrary Lean.
    names = []
    for group in re.findall(r'\(([^():]+):', entry['binders']):
        names.extend(group.split())
    mapping = {n: f'v{i}' for i, n in enumerate(names)}
    term = entry['binders'] + ':' + entry['goal']
    return re.sub(r'\s+', '', re.sub(r'\b\w+\b', lambda m: mapping.get(m[0], m[0]), term))


def load_corpus():
    raw = CORPUS.read_bytes()
    data = json.loads(raw)
    rows = data['entries']
    if data['tag'] != 'v4.19.0' or len(rows) != 24:
        raise ValueError('unexpected corpus')
    counts = Counter((r['split'], r['family']) for r in rows)
    if counts != Counter({('source','Bool'):4, ('source','Option'):4,
                          ('heldout','List'):8, ('heldout','Nat'):8}):
        raise ValueError('family-disjoint split changed')
    for key in ('id', 'upstream_name'):
        if len({r[key] for r in rows}) != len(rows):
            raise ValueError('duplicate id or declaration')
    if len({fingerprint(r) for r in rows}) != len(rows):
        raise ValueError('duplicate normalized statement')
    for r in rows:
        if not re.fullmatch(r't\d\d', r['id']) or not re.fullmatch(r'[A-Za-z]+\.[A-Za-z_][A-Za-z_0-9]*', r['upstream_name']):
            raise ValueError('invalid identifier')
        if any(not re.fullmatch(r'[a-z][a-z0-9_]*', v) for v in r['vars']):
            raise ValueError('invalid variable role')
        if any(x in r['binders'] + r['goal'] for x in ('\n','\r',':=','--','/-',';','#')):
            raise ValueError('unexpected command in corpus')
    return data, sha256(raw).hexdigest()


def task(row):
    return Task(row['id'], row['family'], row['binders'], row['goal'], tuple(row['vars']))


def order(prefix=()):
    return tuple(dict.fromkeys((*prefix, *PLANS)))


def learn(rows):
    families = defaultdict(set)
    support = Counter()
    for row in rows:
        if row['solved']:
            support[row['plan']] += 1
            families[row['plan']].add(row['family'])
    selected = sorted((p for p, n in support.items() if n >= 2),
                      key=lambda p: (-len(families[p]), -support[p], PLANS.index(p)))
    return tuple(selected), {p: {'support':support[p], 'families':sorted(families[p])} for p in PLANS if support[p]}


def tactic(plan, t, extra=(), vocabulary=None):
    names = ', '.join((*(BASE[t.family] if vocabulary is None else vocabulary), *extra))
    simp = f'simp only [{names}]'
    allsimp = f'simp_all only [{names}]'
    v = t.variables[0]
    scripts = {
        'rfl': 'rfl', 'simp': simp, 'ac': 'ac_rfl', 'omega': 'omega',
        'decide': 'decide', 'cases_one': f'cases {v} <;> rfl',
        'cases_all': ' <;> '.join(f'cases {x}' for x in t.variables) + ' <;> rfl',
        'cases_simp': f'cases {v} <;> {allsimp}',
        'induct': f'induction {v} <;> {allsimp}',
        'induct_split': f'induction {v} <;> (try {allsimp}) <;> (try split) <;> (try {allsimp}) <;> (try split) <;> (try {allsimp})',
        'simp_omega': f'(try {simp}) <;> omega',
        'split_omega': f'(try {simp}) <;> (try split) <;> omega',
    }
    return scripts[plan]


def audit(code, log, declaration='m10_trial'):
    if code != 0 or re.search(r'\b(?:error|warning):|sorryAx', log):
        return None
    pattern = rf"'{re.escape(declaration)}' (does not depend on any axioms|depends on axioms: \[([^\]]*)\])"
    hits = re.findall(pattern, log)
    if len(hits) != 1:
        return None
    axioms = sorted(x.strip() for x in hits[0][1].split(',') if x.strip())
    if set(axioms) - ALLOWED_AXIOMS:
        return None
    return axioms


def invoke(exe, path):
    start = monotonic()
    env = {k:v for k,v in os.environ.items() if k not in ('LEAN_PATH','LEAN_SRC_PATH')}
    try:
        p = subprocess.run([exe, str(path)], cwd=ROOT, env=env,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           timeout=TIMEOUT, text=True, encoding='utf-8', errors='replace')
        return p.returncode, p.stdout, round(monotonic()-start,6)
    except subprocess.TimeoutExpired as e:
        output = e.stdout or b''
        if isinstance(output, bytes): output = output.decode('utf-8','replace')
        return 124, output+'\nTIMEOUT\n', round(monotonic()-start,6)


def attempt(exe, out, t, plan, extra, forbidden, vocabulary=None):
    script = tactic(plan,t,extra,vocabulary)
    if any(re.search(r'(?<![\w.])'+re.escape(name)+r'(?![\w.])', script) for name in forbidden):
        raise ValueError('held-out theorem name in proof strategy')
    out.mkdir(parents=True,exist_ok=True)
    path = out / (plan+'.lean')
    source = HEADER+f'\ntheorem m10_trial {t.binders} : {t.goal} := by\n  {script}\n#print axioms m10_trial\n'
    path.write_text(source, encoding='utf-8')
    code, log, seconds = invoke(exe,path)
    path.with_suffix('.log').write_text(log,encoding='utf-8')
    axioms = audit(code,log)
    return {'plan':plan, 'solved':axioms is not None, 'axioms':axioms,
            'returncode':code, 'elapsed_seconds':seconds,
            'source_sha256':sha256(source.encode()).hexdigest()}


def solve(exe, out, tasks, schedule, extra=(), forbidden=(), upfront=0):
    spent = upfront
    rows = []
    for t in tasks:
        trials = []
        for plan in schedule:
            if spent >= BUDGET:
                break
            result = attempt(exe, out/t.id, t, plan, extra, forbidden)
            spent += 1
            trials.append(result)
            if result['solved']:
                break
        success = bool(trials and trials[-1]['solved'])
        rows.append({'id':t.id, 'family':t.family, 'solved':success,
                     'plan':trials[-1]['plan'] if success else None,
                     'axioms':trials[-1]['axioms'] if success else None,
                     'attempts':trials})
    return {'solved':sum(r['solved'] for r in rows), 'total':len(rows),
            'axiom_free':sum(r['solved'] and r['axioms']==[] for r in rows),
            'inference_credits':spent-upfront,'training_credits':upfront,
            'paid_credits':spent, 'reserved_heartbeats':spent*HEARTBEATS,
            'elapsed_inference_seconds':sum(a['elapsed_seconds'] for r in rows for a in r['attempts']),
            'schedule':schedule, 'rows':rows}


def provenance(exe,out,rows):
    # Names appear only in this separate validation file and in the conventional
    # method's source-lemma list. The solver sees statements without names.
    path = out/'Provenance.lean'
    path.write_text(HEADER+'\n'+''.join(
        f'theorem prov_{r["id"]} {r["binders"]} : {r["goal"]} := by\n  apply {r["upstream_name"]}\n'
        for r in rows),encoding='utf-8')
    code,log,seconds=invoke(exe,path)
    (out/'Provenance.log').write_text(log,encoding='utf-8')
    return {'passed':code==0 and not re.search(r'\b(?:error|warning):|sorryAx',log),
            'declarations':len(rows),'elapsed_seconds':seconds,
            'source_sha256':sha256(path.read_bytes()).hexdigest()}


def controls(exe,out):
    cases={'false':'theorem m10_trial (x : Nat) : x+1=x := by omega',
           'sorry':'theorem m10_trial : False := by sorry',
           'foreign':'axiom hidden : False\ntheorem m10_trial : False := hidden'}
    result={}
    for label,statement in cases.items():
        path=out/f'control_{label}.lean'
        path.write_text(HEADER+statement+'\n#print axioms m10_trial\n',encoding='utf-8')
        code,log,_=invoke(exe,path)
        path.with_suffix('.log').write_text(log,encoding='utf-8')
        result[label]=audit(code,log) is None
    return result


def promotion(families):
    result={}
    for family,methods in families.items():
        learned=methods['learned']
        baselines=[methods[x] for x in METHODS if x!='learned']
        maximum=max(b['solved'] for b in baselines)
        cheapest=min(b['paid_credits'] for b in baselines if b['solved']==maximum)
        # Integer cross-products implement the exact predeclared thresholds.
        coverage=(learned['solved']-maximum)*10 >= learned['total']
        savings=learned['solved']>=maximum and cheapest>0 and 5*learned['paid_credits']<=4*cheapest
        result[family]={'best_baseline_solved':maximum,'cheapest_best_baseline_credits':cheapest,
                        'coverage_gate':coverage,'cost_gate':savings,
                        'coverage_gain_pp':100*(learned['solved']-maximum)/learned['total'],
                        'cost_reduction':1-learned['paid_credits']/cheapest if cheapest else None}
    return {'families':result,'passed':all(x['coverage_gate'] for x in result.values())
            or all(x['cost_gate'] for x in result.values())}


def run(out, lean):
    out=Path(out).absolute();out.mkdir(parents=True,exist_ok=True)
    exe=shutil.which(lean)
    if not exe:raise RuntimeError('Lean executable not found')
    exe=str(Path(exe).absolute())
    version=subprocess.check_output([exe,'--version'],text=True,timeout=TIMEOUT).strip()
    if not re.search(r'\bversion 4\.19\.0\b',version) or '6caaee842e94' not in version:
        raise RuntimeError('wrong pinned Lean release')
    data,corpus_hash=load_corpus()
    rows=data['entries']
    src=[task(r) for r in rows if r['split']=='source']
    held={family:[task(r) for r in rows if r['family']==family and r['split']=='heldout'] for family in ('List','Nat')}
    source_names=tuple(r['upstream_name'] for r in rows if r['split']=='source')
    forbidden=tuple(r['upstream_name'] for r in rows if r['split']=='heldout')
    prov=provenance(exe,out,rows);ctrl=controls(exe,out)
    if not prov['passed'] or not all(ctrl.values()):
        raise RuntimeError('provenance or negative-control check failed; see logs')
    training=solve(exe,out/'source',src,PLANS,forbidden=forbidden)
    learned,support=learn(training['rows'])
    frozen={'selected':learned,'support':support,'schedule':order(learned)}
    (out/'frozen_plans.json').write_text(json.dumps(frozen,indent=2)+'\n')
    def evaluate(family,method):
        schedule=(order(learned) if method=='learned' else
                  order(DOMAIN_FIRST[family]) if method=='domain' else PLANS)
        return solve(exe,out/'heldout'/family/method,held[family],schedule,
                     extra=source_names if method=='conventional' else (),
                     forbidden=forbidden,upfront=training['paid_credits'] if method=='learned' else 0)
    families={f:{} for f in held}
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures={(f,m):pool.submit(evaluate,f,m) for f in held for m in METHODS}
        for (f,m),future in futures.items():
            families[f][m]=future.result()
    gate=promotion(families)
    report={'status':'executed','lean_version':version,'corpus_sha256':corpus_hash,
            'provenance':prov,'negative_controls':ctrl,'credit_cap':BUDGET,
            'heartbeats_per_attempt':HEARTBEATS,'training':training,
            'frozen_plans':frozen,'heldout':families,'promotion':gate,
            'amortized_learned_credits':training['paid_credits']+sum(x['learned']['inference_credits'] for x in families.values()),
            'scope':'portable tactic-plan ranking, not new definitions; reserved heartbeat credits, not elapsed compute'}
    (out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    summary={'lean':version,'source_solved':training['solved'],'source_credits':training['paid_credits'],
             'frozen_plans':frozen,'provenance':prov,'negative_controls':ctrl,
             'heldout':{f:{m:{k:r[k] for k in ('solved','total','axiom_free','inference_credits','training_credits','paid_credits')} for m,r in ms.items()} for f,ms in families.items()},
             'promotion':gate,'amortized_learned_credits':report['amortized_learned_credits']}
    print(json.dumps(summary,indent=2))
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path);p.add_argument('--lean',default='lean')
    a=p.parse_args();run(a.out,a.lean)


if __name__=='__main__':
    main()
