"""Induce an ordered-word criterion, certify it, and transport to closure models."""
from collections import deque
from itertools import product, permutations
import json
from pathlib import Path
import argparse

ALPHABET = 'cd'
GOAL = ('dcdc', 'dc')


def words(n):
    return [''.join(w) for k in range(n+1) for w in product(ALPHABET, repeat=k)]


def transitions(w, assumption, cap):
    for i in range(len(w)+1):
        if len(w)<cap:
            for a in ALPHABET: yield w[:i]+a+w[i:], ('ext',i,a)
    for i in range(len(w)-1):
        if w[i]==w[i+1]: yield w[:i]+w[i+1:], ('idem',i,w[i])
    a,b=assumption
    for i in range(len(w)-len(a)+1):
        if w[i:i+len(a)]==a and len(w)-len(a)+len(b)<=cap:
            yield w[:i]+b+w[i+len(a):], ('hyp',i,'')


def prove(lhs,rhs,assumption,cap=6):
    parents={lhs:None}; q=deque([lhs])
    while q and rhs not in parents:
        w=q.popleft()
        for v,rule in transitions(w,assumption,cap):
            if v not in parents: parents[v]=(w,rule);q.append(v)
    if rhs not in parents:return None
    trace=[];w=rhs
    while parents[w] is not None:
        prev,rule=parents[w];trace.append((prev,w,rule));w=prev
    trace.reverse();check(lhs,rhs,assumption,trace);return trace


def check(lhs,rhs,assumption,trace):
    if any(set(w)-set(ALPHABET) for w in (lhs,rhs,*assumption)):raise ValueError('bad word')
    cur=lhs
    for src,dst,(rule,i,a) in trace:
        if src!=cur or type(i) is not int or not 0<=i<=len(src):raise ValueError('bad trace position')
        if rule=='ext' and a in ALPHABET and len(a)==1: expected=src[:i]+a+src[i:]
        elif rule=='idem' and a in ALPHABET and len(a)==1 and src[i:i+2]==a+a:expected=src[:i]+src[i+1:]
        elif rule=='hyp' and a=='' and src[i:i+len(assumption[0])]==assumption[0]:expected=src[:i]+assumption[1]+src[i+len(assumption[0]):]
        else:raise ValueError('invalid rewrite')
        if dst!=expected:raise ValueError('invalid successor')
        cur=dst
    if cur!=rhs:raise ValueError('invalid endpoint')
    return True


def compose(w,c,d):
    maps={'c':c,'d':d};out=tuple(range(len(c)))
    for a in reversed(w):out=tuple(maps[a][i] for i in out)
    return out


def leq(a,b,le):return all(le[x][y] for x,y in zip(a,b))


def law(pair,c,d,le):return leq(compose(pair[0],c,d),compose(pair[1],c,d),le)


def validate_closure(f,le):
    n=len(le)
    if len(f)!=n or any(type(y) is not int or not 0<=y<n for y in f):raise ValueError('bad map')
    if not all(le[x][f[x]] and f[f[x]]==f[x] for x in range(n)) or not all(not le[x][y] or le[f[x]][f[y]] for x in range(n) for y in range(n)):
        raise ValueError('not a closure operator')


def validate_poset(le):
    n=len(le)
    if not all(le[x][x] for x in range(n)) or not all(x==y or not(le[x][y] and le[y][x]) for x in range(n) for y in range(n)) or not all(not(le[x][y] and le[y][z]) or le[x][z] for x in range(n) for y in range(n) for z in range(n)):raise ValueError('not a poset')


def least_closed(le,fixed):
    out=[]
    for x in range(len(le)):
        above=[y for y in fixed if le[x][y]]
        best=[y for y in above if all(le[y][z] for z in above)]
        if len(best)!=1:return None
        out.append(best[0])
    return tuple(out)


def closure_systems(le):
    n=len(le);out=set()
    for mask in range(1,1<<n):
        f=least_closed(le,[i for i in range(n) if mask>>i&1])
        if f is not None:out.add(f)
    return sorted(out)


def subset_order(sets):return tuple(tuple(a&~b==0 for b in sets) for a in sets)


def train():
    models=[]
    for n in (3,4):models.append((f'chain{n}',tuple(tuple(i<=j for j in range(n)) for i in range(n))))
    models.append(('powerset2',subset_order(range(4))))
    cases=[];counts={}
    for name,le in models:
        validate_poset(le);maps=closure_systems(le);counts[name]=len(maps)
        for f in maps:validate_closure(f,le)
        cases.extend((c,d,le,law(GOAL,c,d,le)) for c in maps for d in maps)
    reduced=[w for w in words(3) if all(a!=b for a,b in zip(w,w[1:]))]
    candidates=sorted(((a,b) for a in reduced for b in reduced if a!=b),key=lambda g:(sum(map(len,g)),g))
    exact=[];reject=[]
    for guard in candidates:
        pred=[law(guard,c,d,le) for c,d,le,_ in cases]
        if any(pred) and not all(pred) and pred==[y for _,_,_,y in cases]:exact.append(guard)
    for guard in exact:
        to_goal=prove(*GOAL,guard);to_guard=prove(*guard,GOAL)
        if to_goal is not None and to_guard is not None:
            return {'source_maps':counts,'source_pairs':len(cases),'candidate_count':len(candidates),'empirical_equivalents':exact,'rejected_before_selection':reject,'guard':guard,'sufficiency':to_goal,'necessity':to_guard}
        reject.append(guard)
    raise AssertionError('no checked abstraction')


def topology(n,cap):
    pairs=[(i,j) for i in range(n) for j in range(n) if i!=j];rels=set()
    for mask in range(1<<len(pairs)):
        # Row i contains points below i; close under transitivity.
        r=[1<<i for i in range(n)]
        for k,(i,j) in enumerate(pairs):
            if mask>>k&1:r[i]|=1<<j
        for k in range(n):
            for i in range(n):
                if r[i]>>k&1:r[i]|=r[k]
        rels.add(tuple(r))
    def down(r,a):
        u=0
        for i in range(n):
            if a>>i&1:u|=r[i]
        return u
    maps=sorted({tuple(down(r,a) for a in range(1<<n)) for r in rels})
    return subset_order(range(1<<n)),maps[:cap],len(maps)


def groups(name):
    def mul(a,b):return tuple(a[i] for i in b)
    if name=='S3':elems=sorted(permutations(range(3)))
    elif name=='D4':elems=sorted({tuple((k+sign*i)%4 for i in range(4)) for k in range(4) for sign in (-1,1)})
    else:raise ValueError('unknown group')
    n=len(elems);unit=elems.index(tuple(range(len(elems[0]))));table=[[elems.index(mul(a,b)) for b in elems] for a in elems]
    inverse=[next(j for j in range(n) if table[i][j]==unit and table[j][i]==unit) for i in range(n)]
    assert all(table[table[i][j]][k]==table[i][table[j][k]] for i,j,k in product(range(n),repeat=3))
    sub=[]
    for mask in range(1<<n):
        if not mask>>unit&1:continue
        members=[i for i in range(n) if mask>>i&1]
        if all(mask>>table[i][j]&1 for i in members for j in members):sub.append(mask)
    le=subset_order(sub);maps=set()
    for k in sub:
        a=least_closed(le,[i for i,h in enumerate(sub) if k&~h==0]);assert a is not None;maps.add(a)
        stable=[]
        for i,h in enumerate(sub):
            if all(h>>table[table[g][x]][inverse[g]]&1 for g in range(n) if k>>g&1 for x in range(n) if h>>x&1):stable.append(i)
        b=least_closed(le,stable);assert b is not None;maps.add(b)
    return le,sorted(maps),sub,elems


def evaluate(name,le,maps,guard,labels):
    validate_poset(le)
    for f in maps:validate_closure(f,le)
    metrics={k:{'tp':0,'tn':0,'fp':0,'fn':0} for k in ('unconditional','commutation','learned','expert','direct')}
    strict=None; counts={'fixed_point_checks':0,'join_checks':0,'both_orders_checks':0,'strict_order_checks':0,'consequence_errors':0}
    for ci,c in enumerate(maps):
        for di,d in enumerate(maps):
            dc=compose('dc',c,d);cd=compose('cd',c,d);y=all(dc[dc[i]]==dc[i] for i in range(len(le)))
            p=law(guard,c,d,le);expert=leq(cd,dc,le);commute=cd==dc
            for k,pred in [('unconditional',True),('commutation',commute),('learned',p),('expert',expert),('direct',y)]:metrics[k]['tp' if y and pred else 'tn' if not y and not pred else 'fp' if pred else 'fn']+=1
            if p and not commute and strict is None:
                x=next(i for i in range(len(le)) if dc[i]!=cd[i]);strict={'c_index':ci,'d_index':di,'state':labels[x],'dc':labels[dc[x]],'cd':labels[cd[x]],'c_table':c,'d_table':d,'labels':labels}
            fixed=all(c[d[x]]==d[x] for x in range(len(le)) if c[x]==x)
            common=[x for x in range(len(le)) if c[x]==x and d[x]==x]
            join=least_closed(le,common)
            other=law(guard,d,c,le);actual_other=all(cd[cd[i]]==cd[i] for i in range(len(le)))
            counts['fixed_point_checks']+=1;counts['join_checks']+=1;counts['both_orders_checks']+=1;counts['strict_order_checks']+=1
            counts['consequence_errors']+=sum((fixed!=p,(join==dc)!=p,((p and other)!=commute),((p and not other)!=(y and not actual_other))))
    return {'model':name,'carrier':len(le),'maps':len(maps),'pairs':len(maps)**2,'metrics':metrics,'strict_witness':strict,'consequences':counts}


def run():
    learned=train();g=learned['guard'];rows=[]
    for n in (3,4):
        le,maps,total=topology(n,64);r=evaluate(f'Alexandrov{n}',le,maps,g,list(range(1<<n)));r['available_maps']=total;rows.append(r)
    for name in ('S3','D4'):
        le,maps,sub,elems=groups(name);r=evaluate(name,le,maps,g,sub);r['group_elements']=elems;rows.append(r)
    gate=all(r['metrics']['learned']['fp']==r['metrics']['learned']['fn']==r['consequences']['consequence_errors']==0 for r in rows) and all(any(r['strict_witness'] is not None for r in family) for family in (rows[:2],rows[2:]))
    return {'status':'development_transfer','learned':learned,'models':rows,'scoped_gate':gate,'novelty_claim':False,'scope':'known closure theory rediscovery; no final external theorem-family superiority claim'}


def lean_source(learned):
    """Render the checked word certificates as explicit proof terms in Lean Core."""
    guard=tuple(learned['guard'])
    def term(w):
        out='x'
        for a in reversed(w):out=f'({a} {out})'
        return out
    def proof(lhs,rhs,assumption,trace):
        check(lhs,rhs,assumption,trace)
        ts=[]
        for src,_,(rule,i,a) in trace:
            if rule=='ext':p=f'(ext_{a} {term(src[i:])})'
            elif rule=='idem':p=f'(idem_{a} {term(src[i+2:])})'
            else:p=f'(h {term(src[i+len(assumption[0]):])})'
            for b in reversed(src[:i]):p=f'(mono_{b} {p})'
            ts.append(p)
        out=ts[-1]
        for p in reversed(ts[:-1]):out=f'(tr {p} {out})'
        return out
    a,b=GOAL;u,v=guard
    return ('set_option autoImplicit false\n'
        'theorem m10t_discovered (Carrier : Type) (le : Carrier → Carrier → Prop)\n'
        '    (tr : ∀ {a b z : Carrier}, le a b → le b z → le a z)\n'
        '    (c d : Carrier → Carrier)\n'
        '    (ext_c : ∀ x, le x (c x)) (ext_d : ∀ x, le x (d x))\n'
        '    (mono_c : ∀ {a b}, le a b → le (c a) (c b))\n'
        '    (mono_d : ∀ {a b}, le a b → le (d a) (d b))\n'
        '    (idem_c : ∀ x, le (c (c x)) (c x)) (idem_d : ∀ x, le (d (d x)) (d x))\n'
        f'    : (∀ x, le {term(a)} {term(b)}) ↔ (∀ x, le {term(u)} {term(v)}) := by\n'
        '  constructor\n  · intro h x\n'
        f'    exact {proof(u,v,GOAL,learned["necessity"])}\n'
        '  · intro h x\n'
        f'    exact {proof(a,b,guard,learned["sufficiency"])}\n'
        '#print axioms m10t_discovered\n')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('out',type=Path);p.add_argument('--lean-out',type=Path);a=p.parse_args();r=run();a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2)+'\n');
    if a.lean_out:a.lean_out.parent.mkdir(parents=True,exist_ok=True);a.lean_out.write_text(lean_source(r['learned']))
    print(json.dumps({**r,'models':[{k:v for k,v in row.items() if k not in ('strict_witness','group_elements')} for row in r['models']]},indent=2))
