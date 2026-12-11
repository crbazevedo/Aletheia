"""Discover finite direct-product decompositions from operation tables.

Finite certificates are checked independently; no Lean or universal proof claim.
"""
from dataclasses import dataclass
from itertools import product, combinations
from random import Random
from math import prod
from collections import deque


@dataclass(frozen=True)
class Algebra:
    n: int
    ops: dict  # name -> (arity, flattened table in lexicographic argument order)

    def validate(self):
        if type(self.n) is not int or self.n < 1 or not self.ops:
            raise ValueError('invalid carrier or empty signature')
        for name, (arity, values) in self.ops.items():
            if not isinstance(name, str) or type(arity) is not int or arity not in (0, 1, 2):
                raise ValueError('unsupported operation')
            if len(values) != self.n ** arity or any(type(v) is not int or not 0 <= v < self.n for v in values):
                raise ValueError('invalid operation table')

    def call(self, name, *args):
        arity, values = self.ops[name]
        if len(args) != arity:
            raise ValueError('arity mismatch')
        i = 0
        for a in args:
            if not 0 <= a < self.n:
                raise ValueError('invalid argument')
            i = i*self.n+a
        return values[i]


class DSU:
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, a):
        while self.p[a] != a:
            self.p[a] = self.p[self.p[a]]
            a = self.p[a]
        return a

    def union(self, a, b):
        a, b = self.find(a), self.find(b)
        if a == b:
            return False
        self.p[max(a,b)] = min(a,b)
        return True

    def partition(self):
        ids = {}
        return tuple(ids.setdefault(self.find(a),len(ids)) for a in range(len(self.p)))


def translations(a):
    """All unary basic-operation translations, with other argument fixed."""
    out = set()
    for arity, table in a.ops.values():
        if arity == 1:
            out.add(tuple(table))
        elif arity == 2:
            for x in range(a.n):
                out.add(tuple(table[x*a.n+y] for y in range(a.n)))
                out.add(tuple(table[y*a.n+x] for y in range(a.n)))
    return tuple(sorted(out))


def principal(n, unary, x, y):
    d = DSU(n)
    queue = deque([(x,y)])
    while queue:
        i,j = queue.popleft()
        if d.union(i,j):
            queue.extend((f[i],f[j]) for f in unary)
    return d.partition()


def join(p,q):
    d=DSU(len(p))
    for partition in (p,q):
        representatives={}
        for i,k in enumerate(partition):
            d.union(i,representatives.setdefault(k,i))
    return d.partition()


def congruences(a, cap=512):
    if type(cap) is not int or cap<1:
        raise ValueError('invalid congruence cap')
    unary=translations(a)
    generators=sorted({principal(a.n,unary,x,y) for x,y in combinations(range(a.n),2)})
    identity=tuple(range(a.n))
    known={identity}; queue=deque([identity]); complete=True
    while queue:
        p=queue.popleft()
        for g in generators:
            q=join(p,g)
            if q not in known:
                if len(known)>=cap:
                    complete=False
                    queue.clear()
                    break
                known.add(q); queue.append(q)
        if not complete:
            break
    return sorted(known,key=lambda p:(len(set(p)),p)), complete, len(generators)


def quotient(a,p):
    k=max(p)+1
    reps=[p.index(i) for i in range(k)]
    return Algebra(k,{name:(arity,tuple(p[a.call(name,*(reps[i] for i in args))]
                   for args in product(range(k),repeat=arity))) for name,(arity,_) in a.ops.items()})


def discover(a, cap=512):
    """Return factor tables, maps from original labels, and bounded search log."""
    a.validate()
    parts,complete,g=congruences(a,cap)
    entry={'size':a.n,'principal_pair_closures':a.n*(a.n-1)//2,
           'distinct_principals':g,'congruences':len(parts),'complete':complete,'split':None}
    proper=[p for p in parts if 1<len(set(p))<a.n]
    for p,q in combinations(proper,2):
        k,l=len(set(p)),len(set(q))
        if k*l==a.n and len(set(zip(p,q)))==a.n:
            entry['split']=[k,l]
            fa,ma,la=discover(quotient(a,p),cap)
            fb,mb,lb=discover(quotient(a,q),cap)
            return fa+fb, tuple(tuple(m[p[i]] for i in range(a.n)) for m in ma)+tuple(tuple(m[q[i]] for i in range(a.n)) for m in mb), [entry]+la+lb
    return (a,), (tuple(range(a.n)),), [entry]


def verify(a, factors, maps):
    """Independent checker: exhaustive bijection and preservation of all operations."""
    a.validate()
    if not factors or len(factors)!=len(maps):
        raise ValueError('factor/map mismatch')
    signature={name:arity for name,(arity,_) in a.ops.items()}
    for f,m in zip(factors,maps):
        f.validate()
        if {name:arity for name,(arity,_) in f.ops.items()}!=signature:
            raise ValueError('signature mismatch')
        if len(m)!=a.n or any(type(x) is not int or not 0<=x<f.n for x in m):
            raise ValueError('bad projection')
    if prod(f.n for f in factors)!=a.n or len(set(zip(*maps)))!=a.n:
        raise ValueError('joint projection is not bijective')
    checked=0
    for name,(arity,_) in a.ops.items():
        for args in product(range(a.n),repeat=arity):
            value=a.call(name,*args)
            for f,m in zip(factors,maps):
                if m[value]!=f.call(name,*(m[i] for i in args)):
                    raise ValueError('operation not preserved: '+name)
                checked+=1
    return checked


def certificate(a,factors,maps,log):
    def serial(f):
        return {'n':f.n,'ops':f.ops}
    return {'parent':serial(a),'factors':[serial(f) for f in factors],
            'projections':maps,'search':log,'operation_checks':verify(a,factors,maps)}


def make_algebra(elements, functions, seed=None):
    """Benchmark construction only. Discovery receives the opaque tables alone."""
    labels=list(elements)
    if seed is not None:
        Random(seed).shuffle(labels)
    inverse={e:i for i,e in enumerate(labels)}
    ops={name:(arity,tuple(inverse[fn(*args)] for args in product(labels,repeat=arity)))
         for name,(arity,fn) in functions.items()}
    return Algebra(len(labels),ops),tuple(labels)


def lattice(sizes,seed=None):
    elements=tuple(product(*(range(q) for q in sizes)))
    return make_algebra(elements,{'and':(2,lambda x,y:tuple(map(min,x,y))),
       'not':(1,lambda x:tuple(q-1-v for q,v in zip(sizes,x))),
       'zero':(0,lambda:tuple(0 for q in sizes)),
       'one':(0,lambda:tuple(q-1 for q in sizes))},seed)


def ring(n,seed=None):
    return make_algebra(range(n),{'add':(2,lambda a,b:(a+b)%n),'mul':(2,lambda a,b:a*b%n),
                    'neg':(1,lambda a:-a%n),'zero':(0,lambda:0),'one':(0,lambda:1)},seed)


def oracle_lattice(sizes,labels):
    factors=tuple(lattice((q,))[0] for q in sizes)
    return factors,tuple(tuple(x[j] for x in labels) for j in range(len(sizes)))


def prime_powers(n):
    result=[]; p=2
    while p*p<=n:
        q=1
        while n%p==0:
            n//=p; q*=p
        if q>1: result.append(q)
        p+=1
    if n>1: result.append(n)
    return tuple(result)


def oracle_ring(n,labels):
    powers=prime_powers(n)
    return tuple(ring(q)[0] for q in powers),tuple(tuple(x%q for x in labels) for q in powers)


def lattice_atoms(a):
    """Same fixed M03 vocabulary, evaluated using abstract operations."""
    z,t=a.call('zero'),a.call('one')
    neg=lambda x:a.call('not',x)
    meet=lambda x,y:a.call('and',x,y)
    le=lambda x,y:meet(x,y)==x
    out={}
    for i,name in enumerate(('x','y')):
        for label,fn in [('bottom',lambda x:x==z),('top',lambda x:x==t),
                         ('boolean',lambda x:meet(x,neg(x))==z),('fixed',lambda x:x==neg(x)),
                         ('below_neg',lambda x:le(x,neg(x))),('above_neg',lambda x:le(neg(x),x))]:
            out[f'{label}({name})']=lambda *r,i=i,fn=fn:fn(r[i])
    out.update({'x=y':lambda x,y:x==y,'x<=y':le,'y<=x':lambda x,y:le(y,x),
                'x=neg(y)':lambda x,y:x==neg(y),'x<=neg(y)':lambda x,y:le(x,neg(y)),
                'neg(y)<=x':lambda x,y:le(neg(y),x)})
    return out


def term(a,t,row):
    if t[0]=='v': return row[t[1]]
    return a.call(t[0],*(term(a,x,row) for x in t[1:]))


def frozen_rules():
    from .structural import checked, size
    from .repair import dataset,pool,synthesize
    _,_,_,eqs=checked(2,2,(),7,30000,True)
    source=[lattice((q,))[0] for q in (3,4,5)]
    rules=[]
    for lhs,rhs in sorted(eqs,key=lambda p:(size(p[0])+size(p[1]),repr(p))):
        data=[dataset(str(a.n),product(range(a.n),repeat=2),lattice_atoms(a),lambda *r:True,
                      lambda *r,a=a:term(a,lhs,r)==term(a,rhs,r)) for a in source]
        rules.append((lhs,rhs,synthesize(pool(data))['rules']['dnf']))
    return rules


def row_atoms(a):
    predicates=lattice_atoms(a)
    return {(x,y):{k for k,p in predicates.items() if p(x,y)} for x,y in product(range(a.n),repeat=2)}


def accepted(atoms,rule):
    clauses=tuple(map(frozenset,rule))
    return {r for r,truth in atoms.items() if any(c<=truth for c in clauses)}


def metrics(truth,guess):
    return {'positives':len(truth),'accepted_positive':len(truth&guess),
            'false_accept':len(guess-truth),'missed_positive':len(truth-guess)}


def lift_local(rows,maps,accepted_sets):
    return {r for r in rows if all(tuple(m[x] for x in r) in acc for m,acc in zip(maps,accepted_sets))}


def lattice_benchmark(sizes,rules):
    a,labels=lattice(sizes,17)
    factors,maps,log=discover(a)
    cert=certificate(a,factors,maps,log)
    of,om=oracle_lattice(sizes,labels)
    verify(a,of,om)
    rows=list(product(range(a.n),repeat=2))
    atoms=row_atoms(a); local=list(map(row_atoms,factors)); oracle=list(map(row_atoms,of))
    results=[]
    for lhs,rhs,rule in rules:
        truth={r for r in rows if term(a,lhs,r)==term(a,rhs,r)}
        global_guess=accepted(atoms,rule)
        guess=lift_local(rows,maps,[accepted(at,rule) for at in local])
        og=lift_local(rows,om,[accepted(at,rule) for at in oracle])
        results.append({'lhs':lhs,'rhs':rhs,'global':metrics(truth,global_guess),
                        'local':metrics(truth,guess),'oracle':metrics(truth,og),
                        'oracle_disagreement':len(guess^og)})
    summary={k:{m:sum(r[k][m] for r in results) for m in results[0][k]} for k in ('global','local','oracle')}
    return {'model':'x'.join(map(str,sizes)),'expected_factor_sizes':sorted(sizes),'factor_sizes':sorted(f.n for f in factors),
            'certificate':cert,'summary':summary,'oracle_disagreement':sum(r['oracle_disagreement'] for r in results),'cases':results}


def signs(a,x,y):
    return frozenset(s for s,v in ((1,y),(-1,a.call('neg',y))) if x==v)


def square_equal(a,x,y):
    return a.call('mul',x,x)==a.call('mul',y,y)


def reduced(a):
    z=a.call('zero')
    return all(x==z or a.call('mul',x,x)!=z for x in range(a.n))


def ring_benchmark(n):
    a,labels=ring(n,17)
    factors,maps,log=discover(a)
    cert=certificate(a,factors,maps,log)
    of,om=oracle_ring(n,labels)
    verify(a,of,om)
    active={r for r in product(range(a.n),repeat=2) if square_equal(a,*r)}
    truth={r for r in active if signs(a,*r)}
    naive=set(); shared=set(); oracle=set(); premise_disagreement=0
    for r in product(range(a.n),repeat=2):
        local=[tuple(m[x] for x in r) for m in maps]
        if all(square_equal(f,*p) for f,p in zip(factors,local))!=(r in active):
            premise_disagreement+=1
        if r not in active: continue
        witnesses=[signs(f,*p) for f,p in zip(factors,local)]
        if all(witnesses): naive.add(r)
        if set.intersection(*map(set,witnesses)): shared.add(r)
        if set.intersection(*(set(signs(f,*(m[x] for x in r))) for f,m in zip(of,om))): oracle.add(r)
    bad=sorted(naive-truth)
    example=None
    if bad:
        x,y=bad[0]
        example={'a_b':(labels[x],labels[y]),'factor_sign_sets':[sorted(signs(f,m[x],m[y])) for f,m in zip(factors,maps)]}
    return {'modulus':n,'factor_sizes':sorted(f.n for f in factors),'expected_factor_sizes':sorted(prime_powers(n)),
            'certificate':cert,'active':len(active),'naive':metrics(truth,naive),'shared':metrics(truth,shared),
            'oracle':metrics(truth,oracle),'oracle_disagreement':len(shared^oracle),'premise_disagreement':premise_disagreement,
            'mixed_sign_example':example,'reduced_direct':reduced(a),'reduced_factors':all(map(reduced,factors))}


def run():
    rules=frozen_rules()
    return {'status':'finite_tested','scope':'opaque finite algebras; checked isomorphism certificates; no Lean certification',
            'lattices':[lattice_benchmark(s,rules) for s in ((3,4),(2,5),(3,3),(2,3,4),(2,2,3),(6,),(7,),(9,))],
            'rings':[ring_benchmark(n) for n in (7,8,9,12,15,18,20,25,30)]}


if __name__=='__main__':
    import json
    print(json.dumps(run(),indent=2))
