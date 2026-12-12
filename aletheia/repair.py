"""Finite counterexample-driven hypothesis synthesis; no universal proof claims."""
from dataclasses import dataclass
from itertools import combinations, product
from math import gcd
from .structural import audit_identities


@dataclass(frozen=True)
class Data:
    name: str
    rows: tuple
    atoms: dict
    active: int
    conclusion: int

    @property
    def positive(self):
        return self.active & self.conclusion

    @property
    def negative(self):
        return self.active & ~self.conclusion

    @property
    def full(self):
        return (1 << len(self.rows)) - 1


def mask(rows, predicate):
    return sum(1 << i for i, row in enumerate(rows) if predicate(*row))


def dataset(name, rows, predicates, premise, conclusion):
    rows = tuple(rows)
    return Data(name, rows, {k: mask(rows, p) for k,p in predicates.items()},
                mask(rows, premise), mask(rows, conclusion))


def pool(data):
    """Disjoint union of model assignments; same vocabulary in each model."""
    names = set(data[0].atoms)
    if any(set(d.atoms) != names for d in data):
        raise ValueError('inconsistent atom vocabulary')
    atoms = dict.fromkeys(sorted(names), 0)
    rows, active, conclusion, shift = [], 0, 0, 0
    for d in data:
        for k in atoms:
            atoms[k] |= d.atoms[k] << shift
        active |= d.active << shift
        conclusion |= d.conclusion << shift
        rows.extend((d.name, r) for r in d.rows)
        shift += len(d.rows)
    return Data('pool', tuple(rows), atoms, active, conclusion)


def guard_mask(data, clause):
    m = data.full
    for atom in clause:
        m &= data.atoms[atom]
    return m


def rule_mask(data, rule):
    m = 0
    for clause in rule:
        m |= guard_mask(data, clause)
    return m


def admissible(data, m, conditional):
    # Guard must recover an actual success, not simply assume the conclusion.
    return bool(m & data.positive) and (not conditional or bool(m & ~data.conclusion))


def synthesize(data, conditional=False, width=3):
    """Enumerate minimal sufficient conjunctions; return source-only selectors.

    A clause excludes each negative row iff its atoms hit the set of predicates
    false on that row. Enumerating bounded subsets via masks solves this hitting
    set problem exactly. Nonvacuity and non-conclusion-only are antimonotone.
    """
    if width < 1:
        raise ValueError('width must be positive')
    names = tuple(sorted(data.atoms))
    minimal, tested, pruned = [], 0, 0
    for k in range(width+1):
        for clause in combinations(names,k):
            if any(set(c).issubset(clause) for c in minimal):
                pruned += 1
                continue
            m = guard_mask(data,clause)
            tested += 1
            if admissible(data,m,conditional) and not (m & data.negative):
                minimal.append(clause)
    def select(clauses):
        return (min(clauses, key=lambda c: (-(guard_mask(data,c)&data.positive).bit_count(),len(c),c)),) if clauses else ()
    # Greedy elimination, with deterministic ties; no use of holdout rows.
    current, m, work = (), data.full, 0
    while m & data.negative and len(current)<width:
        choices = []
        for atom in names:
            if atom in current:
                continue
            nxt = m & data.atoms[atom]
            work += 1
            if admissible(data,nxt,conditional) and (nxt&data.negative).bit_count() < (m&data.negative).bit_count():
                choices.append(((nxt&data.negative).bit_count(),-(nxt&data.positive).bit_count(),atom,nxt))
        if not choices:
            break
        _,_,atom,m = min(choices)
        current = tuple(sorted((*current,atom)))
    greedy = (current,) if admissible(data,m,conditional) and not (m&data.negative) else ()
    return {'rules': {'unconditional':select([c for c in minimal if not c]),
                      'single':select([c for c in minimal if len(c)<=1]),
                      'greedy':greedy,'exact':select(minimal),'dnf':tuple(minimal)},
            'minimal':tuple(minimal), 'tested':tested,'pruned':pruned,'greedy_tested':work}


def measure(d,rule):
    m = rule_mask(d,rule)
    bad = m & d.negative
    idx = (bad & -bad).bit_length()-1 if bad else None
    return {'model':d.name,'positive':d.positive.bit_count(),'negative':d.negative.bit_count(),
            'accepted_positive':(m&d.positive).bit_count(),'false_accept':bad.bit_count(),
            'counterexample':d.rows[idx] if idx is not None else None,
            'exact_on_active':(m&d.active)==d.positive}


def case(name, source, held, conditional=False):
    train = pool(source)
    result = synthesize(train,conditional)
    metrics = {}
    for method, rule in result['rules'].items():
        metrics[method] = {'rule':rule,'clauses':len(rule),'literals':sum(map(len,rule)),
                           'source':measure(train,rule),'held':[measure(d,rule) for d in held]}
        assert metrics[method]['source']['false_accept']==0
    return {'case':name,'conditional':conditional,'source_models':[d.name for d in source],
            'minimal':result['minimal'],'work':{k:result[k] for k in ('tested','pruned','greedy_tested')},'methods':metrics}


def chain_model(sizes):
    elements = tuple(product(*(range(q) for q in sizes)))
    zero = tuple(0 for _ in sizes)
    top = tuple(q-1 for q in sizes)
    def neg(x): return tuple(q-1-v for q,v in zip(sizes,x))
    def meet(x,y): return tuple(map(min,x,y))
    def le(x,y): return all(a<=b for a,b in zip(x,y))
    def term(t,row):
        if t[0]=='v': return row[t[1]]
        if t[0]=='not': return neg(term(t[1],row))
        if t[0]=='and': return meet(term(t[1],row),term(t[2],row))
        raise ValueError(t[0])
    predicates = {}
    for i,name in enumerate(('x','y')):
        for label,fn in [('bottom',lambda x:x==zero),('top',lambda x:x==top),
                         ('boolean',lambda x:meet(x,neg(x))==zero),('fixed',lambda x:x==neg(x)),
                         ('below_neg',lambda x:le(x,neg(x))),('above_neg',lambda x:le(neg(x),x))]:
            predicates[f'{label}({name})'] = lambda *row,i=i,fn=fn:fn(row[i])
    predicates.update({'x=y':lambda x,y:x==y,'x<=y':le,'y<=x':lambda x,y:le(y,x),
                       'x=neg(y)':lambda x,y:x==neg(y),'x<=neg(y)':lambda x,y:le(x,neg(y)),
                       'neg(y)<=x':lambda x,y:le(neg(y),x)})
    rows = tuple(product(elements,repeat=2))
    return 'x'.join(map(str,sizes)), rows, predicates, term


def chain_cases():
    from .structural import checked, evaluate, context, size
    _,_,_,eqs = checked(2,2,(),7,30000,True)
    equations = sorted(eqs,key=lambda p:(size(p[0])+size(p[1]),repr(p)))
    assert len(equations)==audit_identities()['boolean_equalities']
    models = [chain_model(s) for s in [(3,),(4,),(5,),(6,),(7,),(8,),(3,4)]]
    out=[]
    for lhs,rhs in equations:
        data = [dataset(name,rows,pred,lambda *r:True,
                        lambda *r,term=term:term(lhs,r)==term(rhs,r)) for name,rows,pred,term in models]
        out.append(case({'lhs':lhs,'rhs':rhs},data[:3],data[3:]))
    return out


RING_CASES = ('mul_cancel','zero_product','square_equality','idempotents','square_zero','inverse_unique','add_cancel')


def ring_model(n,task):
    unit = lambda x:gcd(x,n)==1
    if task=='mul_cancel':
        arity=3; premise=lambda a,b,c:a*b%n==a*c%n; conclusion=lambda a,b,c:b==c
    elif task=='zero_product':
        arity=2; premise=lambda a,b:a*b%n==0; conclusion=lambda a,b:a==0 or b==0
    elif task=='square_equality':
        arity=2; premise=lambda a,b:a*a%n==b*b%n; conclusion=lambda a,b:a==b or (a+b)%n==0
    elif task=='idempotents':
        arity=1; premise=lambda a:a*a%n==a; conclusion=lambda a:a in (0,1)
    elif task=='square_zero':
        arity=1; premise=lambda a:a*a%n==0; conclusion=lambda a:a==0
    elif task=='inverse_unique':
        arity=3; premise=lambda a,b,c:a*b%n==1 and a*c%n==1; conclusion=lambda a,b,c:b==c
    elif task=='add_cancel':
        arity=3; premise=lambda a,b,c:(a+b)%n==(a+c)%n; conclusion=lambda a,b,c:b==c
    else: raise ValueError(task)
    pred={}
    for i,name in enumerate('abc'[:arity]):
        for label,fn in [('zero',lambda a:a==0),('one',lambda a:a==1),('nonzero',lambda a:a!=0),
                         ('unit',unit),('nonunit',lambda a:not unit(a)),('square_zero',lambda a:a*a%n==0)]:
            pred[f'{label}({name})']=lambda *r,i=i,fn=fn:fn(r[i])
    for i,j in combinations(range(arity),2):
        x,y='abc'[i],'abc'[j]
        for label,fn in [('equal',lambda a,b:a==b),('opposite',lambda a,b:(a+b)%n==0),
                         ('diff_unit',lambda a,b:unit((a-b)%n)),('sum_unit',lambda a,b:unit((a+b)%n)),
                         ('prod_unit',lambda a,b:unit(a*b%n))]:
            pred[f'{label}({x},{y})']=lambda *r,i=i,j=j,fn=fn:fn(r[i],r[j])
    return dataset(f'Z/{n}Z',product(range(n),repeat=arity),pred,premise,conclusion)


def ring_cases():
    out=[]
    for task in RING_CASES:
        data=[ring_model(n,task) for n in (4,6,8,9,10,7,12,15,16,25)]
        out.append(case(task,data[:5],data[5:],True))
    return out


def summary(cases):
    output={}
    for method in ('unconditional','single','greedy','exact','dnf'):
        records=[c['methods'][method] for c in cases]
        held=[m for r in records for m in r['held']]
        output[method]={'selected_cases':sum(bool(r['rule']) for r in records),
                        'sound_nonempty_cases':sum(bool(r['rule']) and all(not h['false_accept'] for h in r['held']) for r in records),
                        'false_accept_cases':sum(any(h['false_accept'] for h in r['held']) for r in records),
                        'positive':sum(h['positive'] for h in held),'accepted_positive':sum(h['accepted_positive'] for h in held),
                        'false_accept':sum(h['false_accept'] for h in held),
                        'total_clauses':sum(r['clauses'] for r in records),'total_literals':sum(r['literals'] for r in records)}
    return output


def run():
    a,b=chain_cases(),ring_cases()
    return {'status':'finite_tested','scope':'frozen grammar, bounded conjunctions; no universal proof',
            'chain':{'summary':summary(a),'cases':a},'ring':{'summary':summary(b),'cases':b}}


if __name__=='__main__':
    import json
    print(json.dumps(run(),indent=2))
