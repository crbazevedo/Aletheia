"""Distributivity and universal gluing of finite union-generated interfaces."""
from collections import Counter
from functools import lru_cache
from itertools import product
import json


def bits(m):
    while m:
        b=m & -m
        yield b.bit_length()-1
        m-=b


def union(xs):
    r=0
    for x in xs:r|=x
    return r


def validate(q,F):
    F=tuple(F)
    if type(q) is not int or q<1 or any(type(x) is not int or not 0<x<(1<<q) for x in F) or len(set(F))!=len(F):
        raise ValueError('invalid support family')
    return tuple(sorted(F))


def generated(F):
    L={0}
    for u in F:L.update(x|u for x in tuple(L))
    return tuple(sorted(L))


def interior(F,s):return union(u for u in F if u&s==u)


def markers(q,F):
    F=validate(q,F)
    # Join-irreducibles are generators not expressible as a union of proper generators.
    J=[j for j in F if union(u for u in F if u!=j and u&j==u)!=j]
    return {j:j&~union(u for u in F if j&u!=j) for j in J}


@lru_cache(None)
def laws(L):
    """Independent lattice identity, with internal meet (not ambient intersection)."""
    def meet(a,b):return union(x for x in L if x&(a&b)==x)
    M={(a,b):meet(a,b) for a,b in product(L,repeat=2)}
    closed=all(a&b in L for a,b in M)
    dist=all(M[a,b|c]==(M[a,b]|M[a,c]) for a,b,c in product(L,repeat=3))
    return dist,closed


def row_masks(q,n,T):return tuple((T>>(i*n))&((1<<n)-1) for i in range(q))


def col_masks(q,n,T):return tuple(sum(1<<i for i in range(q) if T>>(i*n+j)&1) for j in range(n))


def validate_relation(q,n,T):
    if type(q) is not int or type(n) is not int or min(q,n)<1 or type(T) is not int or not 0<=T<1<<(q*n):
        raise ValueError('invalid relation')


def locally_exact(q,n,F,G,T):
    validate_relation(q,n,T);F=validate(q,F);G=validate(n,G)
    return all(interior(F,c)==c for c in col_masks(q,n,T)) and all(interior(G,r)==r for r in row_masks(q,n,T))


def safe_join(q,n,F,G,T):
    """Direct enumeration of products, independent of marker/lattice decisions."""
    validate_relation(q,n,T);F=validate(q,F);G=validate(n,G)
    out=0
    for u in F:
        for v in G:
            rect=sum(1<<(n*i+j) for i,j in product(bits(u),bits(v)))
            if rect&T==rect:out|=rect
    return out


def incidence(q,F):
    F=validate(q,F);n=max(1,len(F))
    T=sum(1<<(n*i+j) for j,u in enumerate(F) for i in bits(u))
    G=tuple(sorted(set(row_masks(q,n,T))-{0}))
    return n,G,T


def certificate(q,F):
    F=validate(q,F);M=markers(q,F)
    if all(M.values()):
        r={'status':'universal','markers':[[j,next(bits(m))] for j,m in M.items()]}
    else:
        n,G,T=incidence(q,F)
        r={'status':'obstruction','n':n,'G':G,'T':T,'irreducible':next(j for j,m in M.items() if not m)}
    verify(q,F,r)
    return r


def verify(q,F,cert):
    F=validate(q,F)
    # Recompute irreducibles by enumerating union closure, not by the generator test.
    L=generated(F)
    J=[j for j in L if j and not any(a!=j and b!=j and a|b==j for a,b in product(L,repeat=2))]
    if cert['status']=='universal':
        pairs=cert['markers'];D=dict(pairs)
        if len(pairs)!=len(D) or set(D)!=set(J):raise ValueError('missing/duplicate irreducible')
        for j,p in D.items():
            if type(p) is not int or not 0<=p<q or not j>>p&1 or any(bool(u>>p&1)!=(u&j==j) for u in F):
                raise ValueError('invalid marker')
    elif cert['status']=='obstruction':
        j=cert['irreducible'];n,G,T=cert['n'],cert['G'],cert['T']
        if j not in J or not locally_exact(q,n,F,G,T) or safe_join(q,n,F,G,T)==T:
            raise ValueError('invalid obstruction')
    else:raise ValueError('unknown certificate')
    return True


def run_families():
    reports=[]
    for q in range(1,5):
        counts=Counter();lattices=set();first_nondist=None;first_overlap=None
        for f in range(1<<(2**q-1)):
            F=tuple(i+1 for i in bits(f));L=generated(F);lattices.add(L)
            dist,closed=laws(L);M=markers(q,F);r=certificate(q,F)
            n,G,T=incidence(q,F)
            if not locally_exact(q,n,F,G,T):raise AssertionError('incidence not local')
            exact=safe_join(q,n,F,G,T)==T
            assert dist==all(M.values())==exact==(r['status']=='universal')
            counts['families']+=1
            counts['distributive' if dist else 'nondistributive']+=1
            counts['ambient_meet_closed' if closed else 'ambient_meet_not_closed']+=1
            if dist and not closed:counts['distributive_not_ambient_meet_closed']+=1
            key=(len(F),f)
            if not dist and (first_nondist is None or key<first_nondist[0]):first_nondist=(key,F,r)
            if dist and not closed and (first_overlap is None or key<first_overlap[0]):first_overlap=(key,F,r)
        reports.append({'q':q,'counts':dict(counts),'distinct_lattices':len(lattices),'smallest_nondistributive':first_nondist,'smallest_dist_not_ambient_meet_closed':first_overlap})
    return reports


def run_triples():
    # All 3x3 relations and all pairs of support families, including empty.
    q=3;families=[tuple(i+1 for i in bits(f)) for f in range(128)]
    lattices=[set(generated(F)) for F in families]
    dist=[laws(tuple(sorted(L)))[0] for L in lattices]
    boxes=[[sum(1<<(3*i+j) for i,j in product(bits(u),bits(v))) for v in range(8)] for u in range(8)]
    counts=Counter();first_bad=None;first_both_nondist_good=None;first_nonempty_both_nondist_good=None
    for T in range(512):
        cols=set(col_masks(3,3,T));rows=set(row_masks(3,3,T))
        left=[i for i,L in enumerate(lattices) if cols<=L]
        right=[i for i,L in enumerate(lattices) if rows<=L]
        # For a given left support family, aggregate each right generator's safe cells.
        for l in left:
            V=[union(boxes[u][v] for u in families[l] if boxes[u][v]&T==boxes[u][v]) for v in range(8)]
            for r in right:
                exact=union(V[v] for v in families[r])==T
                counts['locally_exact_triples']+=1
                either=dist[l] or dist[r]
                counts['at_least_one_distributive' if either else 'both_nondistributive']+=1
                if either and not exact:raise AssertionError('distributive sufficiency failed')
                if exact:
                    counts['joint_exact']+=1
                    if not either:
                        counts['both_nondistributive_joint_exact']+=1
                        item=(T,families[l],families[r])
                        if first_both_nondist_good is None:first_both_nondist_good=item
                        if T and first_nonempty_both_nondist_good is None:first_nonempty_both_nondist_good=item
                else:
                    counts['joint_inexact']+=1
                    if first_bad is None:first_bad=(T,families[l],families[r])
    return {'counts':dict(counts),'first_bad':first_bad,'first_both_nondist_good':first_both_nondist_good,'first_nonempty_both_nondist_good':first_nonempty_both_nondist_good}


def controls():
    F=(3,6);r=certificate(3,F);assert r['status']=='universal'
    assert laws(generated(F))==(True,False)
    bad=dict(r,markers=[[3,1],[6,1]])
    try:verify(3,F,bad)
    except ValueError:pass
    else:raise AssertionError('bad markers accepted')
    F=(3,5,6);r=certificate(3,F);assert r['status']=='obstruction'
    try:verify(3,F,dict(r,T=0))
    except ValueError:pass
    else:raise AssertionError('bad obstruction accepted')
    for args in [(0,()),(3,(0,)),(3,(8,)),(3,(1,1))]:
        try:certificate(*args)
        except ValueError:pass
        else:raise AssertionError('invalid family accepted')
    assert certificate(1,())['status']=='universal'
    assert safe_join(1,1,(),(),0)==0
    return 'passed'


def run():
    F=(3,6,24,32,45);G=(3,5,54,56);T=65630339003
    assert locally_exact(6,6,F,G,T)
    miss=list(bits(T&~safe_join(6,6,F,G,T)))
    assert miss==[0,1,12,22,23]
    return {'families':run_families(),'triples_3x3':run_triples(),'m11a':{'left_markers':markers(6,F),'right_markers':markers(6,G),'missing':miss},'controls':controls(),'status':'development'}


if __name__=='__main__':print(json.dumps(run(),indent=2))
