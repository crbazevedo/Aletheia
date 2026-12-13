"""Exact finite model validation for the M11-D facet-completion theorem.

Uses bounded int64 products after an explicit no-overflow bound. Mathematical
proof for arbitrary polyhedral cones is in the accompanying research note.
"""
from itertools import product, combinations
from collections import Counter
from math import prod
from functools import lru_cache
import json
import numpy as np
import sympy as sp


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def kron(*vs):
    out=(1,)
    for v in vs:
        out=tuple(x*y for x in out for y in v)
    return out


def square(num,den):
    D=((1,1,0),(1,-1,0),(1,0,1),(1,0,-1))
    E=tuple((den,num*a,num*b) for _,a,b in D)
    X=tuple((1,-a,-b) for _,a,b in D)
    rays=tuple((1,a,b) for a,b in product((-1,1),repeat=2))
    return D,E,X,(1,0,0),rays


def simplex(d,num,den,restored=0):
    D=tuple(tuple(int(i==j) for i in range(d)) for j in range(d))
    E=tuple(tuple(den-num+num*x for x in f) for f in D)
    E=tuple(dict.fromkeys(E+D[:restored]))
    X=tuple(tuple(1-x for x in f) for f in D)
    return D,E,X,(1,)*d,D


MODELS={**{f'square:{n}/{d}':square(n,d) for n,d in ((1,1),(3,4),(1,2))},
        **{f'simplex{q}:{n}/{d}':simplex(q,n,d) for q in (2,3) for n,d in ((1,1),(3,4),(1,2))},
        **{f'simplex3:1/2+{k}':simplex(3,1,2,k) for k in (1,2)}}
TRIPLE=('square:1/2','square:1/1','simplex2:1/2','simplex2:1/1','simplex3:1/2+1')


def verify_model(model):
    D,E,X,c,rays=model
    d=len(c)
    assert sp.Matrix(D).rank()==d and sp.Matrix(E).rank()==d
    assert sp.Matrix(rays).rank()==d
    assert all(dot(f,r)>=0 for f,r in product(D,rays))
    assert all(dot(e,r)>=0 for e,r in product(E,rays))
    assert all(dot(f,c)>0 for f in D)
    # Facet-exposing points certify that the enumerated dual rays are extreme.
    for i,x in enumerate(X):
        assert dot(D[i],x)==0
        assert all(dot(f,x)>0 for j,f in enumerate(D) if i!=j)
        assert all(dot(e,x)>=0 for e in E)
    # Verify the actual missing-ray classification both by exposed-face marker
    # and by testing proportionality to the available generators.
    present=tuple(any(dot(e,x)==0 for e in E) for x in X)
    def proportional(a,b):
        return any(a) and all(a[i]*b[j]==a[j]*b[i] for i,j in product(range(d),repeat=2))
    assert present==tuple(any(proportional(f,e) for e in E) for f in D)
    return present


@lru_cache(None)
def actual_tests(names,k):
    ms=[MODELS[n] for n in names];p=len(ms)
    tests=set()
    for free in combinations(range(p),k):
        for fs in product(*(m[0] if i in free else m[1] for i,m in enumerate(ms))):
            tests.add(kron(*fs))
    return tuple(sorted(tests))


def count_prediction(profile,k):
    cs=[1]
    for a,b in profile:
        new=[0]*(len(cs)+1)
        for i,x in enumerate(cs):
            new[i]+=a*x;new[i+1]+=b*x
        cs=new
    return sum(cs[k+1:])


def primitive(v):
    from functools import reduce
    from math import gcd
    z=reduce(gcd,map(abs,v))
    if not z:raise ValueError("zero product")
    return tuple(x//z for x in v)


def mat(vs):
    return np.array(vs,dtype=np.int64)


def safe_dot(A,v):
    # Bound the entire accumulation, including negative entries, to ensure
    # native integer arithmetic is exact (no unchecked overflow).
    bound=int(np.max(np.abs(A)))*max(map(abs,v),default=0)*len(v)
    if bound>=2**62:raise OverflowError('integer budget exceeded')
    return A@np.asarray(v,dtype=np.int64)


def witnesses(names,k,present):
    ms=[MODELS[n] for n in names];p=len(ms)
    full_ids=tuple(product(*(range(len(m[0])) for m in ms)))
    full=tuple(kron(*(m[0][j] for m,j in zip(ms,js))) for js in full_ids)
    A=mat(full);T=mat(actual_tests(names,k));c=kron(*(m[3] for m in ms))
    missing=[j for j,js in enumerate(full_ids) if sum(not b[i] for b,i in zip(present,js))>k]
    # Independent direct membership: a rank-one extreme product appears iff
    # at least one generated test is positively proportional to it. Normalize
    # primitive integer rays by gcd, not by the missing-count rule.
    actual={primitive(v) for v in actual_tests(names,k)}
    independently_missing=[j for j,v in enumerate(full) if primitive(v) not in actual]
    assert missing==independently_missing
    Tc=safe_dot(T,c);Ac=safe_dot(A,c)
    assert np.all(Tc>0) and np.all(Ac>0)
    checked=0;example=None
    for j in missing:
        js=full_ids[j]
        parts=[kron(*(m[2][js[h]] if i==h else m[3] for i,m in enumerate(ms))) for h in range(p)]
        base=tuple(sum(v) for v in zip(*parts))
        tb=safe_dot(T,base);ab=safe_dot(A,base)
        assert np.all(tb>0) and ab[j]==0 and all(x>0 for i,x in enumerate(ab) if i!=j)
        L=max([1]+[int(a)//int(b)+1 for a,b in zip(Tc,tb)]+[int(a)//int(b)+1 for i,(a,b) in enumerate(zip(Ac,ab)) if i!=j])
        w=tuple(L*b-a for a,b in zip(c,base))
        # Direct raw-tensor dot checks are separate from the facet construction.
        av=safe_dot(A,w);tv=safe_dot(T,w)
        assert np.all(tv>0) and av[j]<0 and all(x>0 for i,x in enumerate(av) if i!=j)
        # Replace the witness by its unperturbed interior-facet vector: it
        # cannot certify the strict violation.
        assert safe_dot(A,base)[j]==0
        checked+=len(av)+len(tv)
        if example is None:
            example={'models':names,'k':k,'facet_indices':js,'witness':w,'target_value':int(av[j]),'test_min':int(tv.min())}
    return len(missing),checked,example,len(T),len(A)


@lru_cache(None)
def repair(b,k):
    # Independently enumerate every subset of missing local rays.
    positions=tuple(i for i,n in enumerate(b) for _ in range(n));N=len(positions)
    assert N<=16
    best=N+1;witness=None
    for mask in range(1<<N):
        cost=mask.bit_count()
        left=list(b)
        for j,i in enumerate(positions):
            if mask>>j&1:left[i]-=1
        if sum(x>0 for x in left)<=k and cost<best:
            best=cost;witness=mask
    predicted=sum(sorted(x for x in b if x)[:max(0,sum(x>0 for x in b)-k)])
    assert best==predicted and witness is not None
    return best,1<<N,witness


def verify_repair(names,k,pres,b,mask):
    ms=[MODELS[n] for n in names];p=len(ms)
    missing=[(i,j) for i,name in enumerate(names) for j,has in enumerate(pres[name]) if not has]
    assert len(missing)==sum(b)
    selected=[pair for j,pair in enumerate(missing) if mask>>j&1]
    full={primitive(kron(*fs)) for fs in product(*(m[0] for m in ms))}
    def observed(add):
        E=[tuple(m[1])+tuple(ms[i][0][j] for h,j in add if h==i) for i,m in enumerate(ms)]
        return {primitive(kron(*fs)) for free in combinations(range(p),k)
                for fs in product(*(m[0] if i in free else E[i] for i,m in enumerate(ms)))}
    assert full<=observed(selected)
    if selected:
        assert not full<=observed(selected[1:])
    return len(selected)


def run():
    pres={n:verify_model(m) for n,m in MODELS.items()}
    totals=Counter();by_k={};repair_cases=set();example=None
    for label,p,names_set,ks in [('bipartite',2,tuple(MODELS),(1,)),('tripartite',3,TRIPLE,range(4))]:
        for names in product(names_set,repeat=p):
            present=[pres[n] for n in names];profile=tuple((sum(x),len(x)-sum(x)) for x in present)
            b=tuple(z for a,z in profile)
            for k in ks:
                n,checks,ex,obs,full=witnesses(names,k,present)
                assert n==count_prediction(profile,k)
                assert (n==0)==(sum(x>0 for x in b)<=k)
                cost,_,mask=repair(b,k);repair_cases.add((b,k))
                assert verify_repair(names,k,pres,b,mask)==cost
                hist=by_k.setdefault(f'{label}:k={k}',Counter())
                hist.update(cases=1,missing_facets=n,strict_cases=int(n>0),repair_cost_sum=cost,checks=checks,observed_test_rows=obs,full_facet_rows=full)
                totals.update(cases=1,missing_facets=n,strict_cases=int(n>0),checks=checks)
                if example is None and names==('square:1/2','square:1/2') and k==1:example=ex
    # A non-extreme new observation cannot restore a missing extreme ray.
    D,E,X,c,rays=MODELS['simplex3:1/2']
    assert verify_model((D,E+((1,1,0),),X,c,rays))==(False,False,False)
    assert verify_model((D,E+(D[0],),X,c,rays))==(True,False,False)
    # Confirm deletion of one essential product inequality is detected even
    # after every other full product inequality is present.
    assert example and example['target_value']<0 and example['test_min']>0
    assert totals['missing_facets']<=100000
    return {'model_missing_rays':{n:len(x)-sum(x) for n,x in pres.items()},
            'groups':{k:dict(v) for k,v in by_k.items()},'totals':dict(totals),
            'repair_profiles':len(repair_cases),'repair_subsets':sum(repair(b,k)[1] for b,k in repair_cases),
            'repaired_cases_checked':totals['cases'],
            'noisy_square_witness':example,'controls':'passed'}

if __name__=='__main__':print(json.dumps(run(),indent=2))
