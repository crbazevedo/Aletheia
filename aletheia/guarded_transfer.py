"""M10-R1: guarded proof-plan transfer, with a frozen external test corpus."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from hashlib import sha256
import argparse
import json
import re
import shutil
import subprocess

from . import proof_transfer as base

ROOT=base.ROOT
CORPUS=ROOT/'benchmarks/m10r1/corpus.json'
TRAIN=('cases_one','induct','ac','omega')
FEATURES=('recursive','numeric','shallow_constructor','single_data','higher_order',
          'order_or_iff','multiplication','branching')
ADAPTER={
    'Bool':(False,False,True), 'Option':(False,False,True),
    'List':(True,False,False), 'Nat':(True,True,False),
    'Sum':(False,False,True), 'Int':(False,True,True),
}
VOCAB={**base.BASE,
    'Sum':('Sum.isLeft','Sum.isRight','Sum.getLeft?','Sum.getRight?',
           'Sum.swap','Sum.map','Sum.elim','Option.map','Function.comp',
           'id','Bool.not','eq_self_iff_true','reduceCtorEq',
           'Option.some.injEq','Sum.inl.injEq','Sum.inr.injEq'),
    'Int':('Int.add_assoc','Int.add_comm','Int.add_left_comm','Int.mul_assoc',
           'Int.mul_comm','Int.mul_left_comm','Int.min_def','Int.max_def',
           'Int.sub_eq_add_neg','Int.add_zero','Int.zero_add','Int.neg_neg',
           'Int.add_left_neg','Int.add_right_neg','if_pos','if_neg'),
}
EXPERT={'Sum':('cases_one','cases_simp','simp'),
        'Int':('omega','ac','simp_omega','split_omega')}
METHODS=('direct','conventional','global','learned','domain')
SOURCE_IDS=('t00','t03','t04','t07','t08','t15','t16','t23')


def load():
    old,old_hash=base.load_corpus()
    raw=CORPUS.read_bytes()
    data=json.loads(raw)
    if data['tag']!='v4.19.0' or tuple(data['development_ids'])!=SOURCE_IDS:
        raise ValueError('unexpected corpus metadata')
    source=[r for r in old['entries'] if r['id'] in SOURCE_IDS]
    held=data['entries']
    if len(source)!=8 or Counter(r['family'] for r in held)!=Counter({'Sum':16,'Int':16}):
        raise ValueError('incorrect corpus size')
    if any(r['split']!='heldout' for r in held):
        raise ValueError('unexpected split')
    rows=old['entries']+held
    for key in ('id','upstream_name'):
        if len({r[key] for r in rows})!=len(rows):
            raise ValueError('duplicate declaration or ID')
    if len({base.fingerprint(r) for r in rows})!=len(rows):
        raise ValueError('duplicate normalized statement')
    for r in held:
        if not re.fullmatch(r'r\d\d',r['id']) or not re.fullmatch(r'(Sum|Int)\.[A-Za-z_][A-Za-z_0-9?]*',r['upstream_name']):
            raise ValueError('invalid identifier')
        if any(not re.fullmatch(r'[a-z][a-z0-9_]*',v) for v in r['vars']):
            raise ValueError('invalid variable')
        if any(x in r['binders']+r['goal'] for x in ('\n','\r',':=','--','/-',';','#')):
            raise ValueError('unexpected command')
        if r['source'] not in data['sources'] or type(r['line']) is not int or r['line']<1:
            raise ValueError('missing provenance')
    return source,held,{'development_sha256':old_hash,'heldout_sha256':sha256(raw).hexdigest()}


def features(t):
    a,b,c=ADAPTER[t.family]
    vals=(a,b,c,len(t.variables)==1,'→' in t.binders,
          any(x in t.goal for x in ('≤','<','≥','>','↔')),
          '*' in t.goal,bool(re.search(r'\b(?:min|max|if)\b',t.goal)))
    return dict(zip(FEATURES,vals))


def matches(guard,fs):
    return all(fs[k]==v for k,v in guard)


def rate(success,n):
    return Q(success+1,n+2)


def fit(rows):
    """Learn from a complete matrix, never from held-out outcomes."""
    if len(rows)!=8 or any(set(r['outcomes'])!=set(TRAIN) for r in rows):
        raise ValueError('incomplete development matrix')
    result={}
    for plan in TRAIN:
        total=sum(r['outcomes'][plan] for r in rows)
        prior=rate(total,len(rows))
        guards=[]
        for k in (1,2):
            for names in combinations(FEATURES,k):
                for vals in product((False,True),repeat=k):
                    g=tuple(zip(names,vals))
                    members=[r for r in rows if matches(g,r['features'])]
                    successes=[r for r in members if r['outcomes'][plan]]
                    families=sorted({r['family'] for r in successes})
                    n,s=len(members),len(successes)
                    if n>=2 and s>=2 and len(families)>=2 and rate(s,n)-prior>=Q(1,10):
                        guards.append({'literals':g,'support':n,'success':s,'families':families,
                                       'score':str(rate(s,n))})
        guards.sort(key=lambda g:(-Q(g['score']),-g['support'],len(g['literals']),g['literals']))
        result[plan]={'prior':str(prior),'success':total,'guards':guards}
    return result


def schedule(model,t,guarded):
    fs=features(t)
    scores={}
    selected={}
    for p in TRAIN:
        best=next((g for g in model[p]['guards'] if guarded and matches(g['literals'],fs)),None)
        scores[p]=Q(best['score'] if best else model[p]['prior'])
        if best:
            selected[p]=best['literals']
    prefix=sorted(TRAIN,key=lambda p:(-scores[p],base.PLANS.index(p)))
    return base.order(prefix),selected


def evaluate(exe,out,tasks,model,method,source_names,forbidden,training_cost):
    upfront=training_cost if method in ('global','learned') else 0
    spent=upfront
    rows=[]
    for t in tasks:
        chosen={}
        if method in ('global','learned'):
            plans,chosen=schedule(model,t,method=='learned')
        elif method=='domain':
            plans=base.order(EXPERT[t.family])
        else:
            plans=base.PLANS
        trials=[]
        for p in plans:
            if spent>=base.BUDGET:
                break
            trial=base.attempt(exe,out/t.id,t,p,source_names if method=='conventional' else (),
                               forbidden,VOCAB[t.family])
            trials.append(trial)
            spent+=1
            if trial['solved']:
                break
        success=bool(trials and trials[-1]['solved'])
        rows.append({'id':t.id,'solved':success,'plan':trials[-1]['plan'] if success else None,
                     'axioms':trials[-1]['axioms'] if success else None,'schedule':plans,
                     'matched_guards':chosen,'attempts':trials})
    return {'solved':sum(r['solved'] for r in rows),'total':len(rows),
            'axiom_free':sum(r['solved'] and r['axioms']==[] for r in rows),
            'inference_credits':spent-upfront,'training_credits':upfront,'paid_credits':spent,
            'elapsed_inference_seconds':sum(a['elapsed_seconds'] for r in rows for a in r['attempts']),
            'guard_matches':sum(bool(r['matched_guards']) for r in rows),'rows':rows}


def promotion(families):
    result={}
    for f,methods in families.items():
        learned=methods['learned']
        baselines=[methods[m] for m in METHODS if m!='learned']
        maximum=max(b['solved'] for b in baselines)
        cheapest=min(b['paid_credits'] for b in baselines if b['solved']==maximum)
        coverage=(learned['solved']-maximum)*10>=learned['total']
        cost=learned['solved']>=maximum and cheapest>0 and 5*learned['paid_credits']<=4*cheapest
        floor=learned['training_credits']+maximum
        result[f]={'best_baseline_solved':maximum,'cheapest_best_baseline_credits':cheapest,
                   'coverage_gate':coverage,'cost_gate':cost,
                   'coverage_gain_pp':100*(learned['solved']-maximum)/learned['total'],
                   'cost_reduction':1-learned['paid_credits']/cheapest if cheapest else None,
                   'perfect_inference_paid_floor':floor,'cost_gate_feasible_at_floor':5*floor<=4*cheapest,
                   'coverage_gate_possible_from_ceiling':(learned['total']-maximum)*10>=learned['total']}
    return {'families':result,'passed':all(x['coverage_gate'] for x in result.values())
            or all(x['cost_gate'] for x in result.values())}


def run(out,lean):
    out=Path(out).absolute()
    out.mkdir(parents=True,exist_ok=True)
    exe=shutil.which(lean)
    if not exe:raise RuntimeError('Lean executable not found')
    exe=str(Path(exe).absolute())
    version=subprocess.check_output([exe,'--version'],text=True,timeout=base.TIMEOUT).strip()
    if not re.search(r'\bversion 4\.19\.0\b',version) or '6caaee842e94' not in version:
        raise RuntimeError('wrong pinned Lean release')
    source,held,hashes=load()
    forbidden=tuple(r['upstream_name'] for r in held)
    source_names=tuple(r['upstream_name'] for r in source)
    prov=base.provenance(exe,out,source+held)
    ctrl=base.controls(exe,out)
    if not prov['passed'] or not all(ctrl.values()):
        raise RuntimeError('provenance/control failure; inspect logs')
    matrix=[]
    for r in source:
        t=base.task(r)
        trials=[base.attempt(exe,out/'source'/t.id,t,p,(),forbidden,VOCAB[t.family]) for p in TRAIN]
        matrix.append({'id':t.id,'family':t.family,'features':features(t),
                       'outcomes':{x['plan']:x['solved'] for x in trials},'attempts':trials})
    training_cost=sum(len(r['attempts']) for r in matrix)
    if training_cost!=32:raise AssertionError('unexpected training cost')
    model=fit(matrix)
    (out/'frozen_guards.json').write_text(json.dumps(model,indent=2)+'\n')
    tasks={f:[base.task(r) for r in held if r['family']==f] for f in ('Sum','Int')}
    families={f:{} for f in tasks}
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures={(f,m):pool.submit(evaluate,exe,out/'heldout'/f/m,tasks[f],model,m,
                                   source_names,forbidden,training_cost) for f in tasks for m in METHODS}
        for (f,m),future in futures.items():
            families[f][m]=future.result()
    gate=promotion(families)
    report={'status':'executed','lean_version':version,'corpus_hashes':hashes,'provenance':prov,
            'negative_controls':ctrl,'training_matrix':matrix,'training_credits':training_cost,
            'frozen_guards':model,'heldout':families,'promotion':gate,
            'amortized_credits':{m:(training_cost if m in ('global','learned') else 0)+
                                  sum(x[m]['inference_credits'] for x in families.values()) for m in METHODS},
            'scope':'empirical structural guard selection; not mathematical hypothesis or proof-runtime guarantee'}
    (out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    summary={'version':version,'corpus_hashes':hashes,'provenance':prov,'negative_controls':ctrl,
             'training_credits':training_cost,'training_outcomes':[{k:r[k] for k in ('id','family','outcomes')} for r in matrix],
             'model':{p:{'prior':v['prior'],'guard_count':len(v['guards']),'best_guards':v['guards'][:3]} for p,v in model.items()},
             'heldout':{f:{m:{k:r[k] for k in ('solved','total','axiom_free','inference_credits','training_credits','paid_credits','guard_matches')} for m,r in ms.items()} for f,ms in families.items()},
             'promotion':gate,'amortized_credits':report['amortized_credits']}
    print(json.dumps(summary,indent=2))
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--lean',default='lean')
    a=p.parse_args();run(a.out,a.lean)


if __name__=='__main__':main()
