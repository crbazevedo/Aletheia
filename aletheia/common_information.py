"""Exact common-information defect discovery and compositional certificates."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from random import Random
import argparse
import json

A,B,Z=1,2,4
C1,C2=8,16
ZERO=()


def add(*vs):
    out=Counter()
    for v in vs:
        for m,c in v:out[m]+=c
    return tuple(sorted((m,c) for m,c in out.items() if c))


def scale(v,c):return tuple((m,x*c) for m,x in v if x*c)


def h(m,normal=True):
    if normal and m&(A|B):m &= ~Z
    return ((m,1),) if m else ZERO


def atom(kind,a,b=0,c=0):
    if kind=='i':
        a,b=sorted((a,b))
    return kind,a,b,c


def info(a,b,c=0):return atom('i',a,b,c)
def entropy(a,c=0):return atom('h',a,0,c)


def vector(t,normal=True):
    kind,a,b,c=t
    if kind=='h':
        return add(h(a|c,normal),scale(h(c,normal),-1))
    if kind=='i':
        return add(h(a|c,normal),h(b|c,normal),scale(h(a|b|c,normal),-1),scale(h(c,normal),-1))
    raise ValueError('bad term')


def delta(normal=True):return vector(info(A,B,Z),normal)


def cs(k):return tuple(1<<(3+i) for i in range(k))


def gap(k,normal=True):
    conditioning=cs(k)
    return add(*(vector(info(A,B,c),normal) for c in conditioning),
               *(h(c,normal) for c in conditioning),
               scale(h(sum(conditioning),normal),-1),
               scale(vector(info(A,B),normal),-(k-1)))


def grammar():
    xs=(A,B,C1,C2)
    terms=set()
    for a,b in combinations(xs,2):
        rest=[x for x in xs if x not in (a,b)]
        for bits in product((0,1),repeat=len(rest)):
            terms.add(info(a,b,Z|sum(x for x,b in zip(rest,bits) if b)))
    for bits in product((0,1),repeat=2):
        terms.add(entropy(Z,sum(c for c,b in zip((C1,C2),bits) if b)))
    # Exact coefficient duplicates carry no independent search value.
    unique={}
    for t in sorted(terms):
        v=vector(t)
        if v:unique.setdefault(v,t)
    return tuple(sorted(unique.values()))


def verify_local(alpha,terms):
    if type(alpha) is not int or alpha not in (0,1,2) or len(terms)>4:
        raise ValueError('outside registered certificate grammar')
    if any(t not in grammar() for t in terms):raise ValueError('bad nonnegative term')
    if add(gap(2),scale(delta(),alpha))!=add(*(vector(t) for t in terms)):
        raise ValueError('coefficient certificate mismatch')
    return True


def discover():
    terms=grammar();vs=[vector(t) for t in terms];tables={}
    count=0
    for n in (0,1,2):
        entries={}
        for ids in combinations_with_replacement(range(len(terms)),n):
            entries.setdefault(add(*(vs[i] for i in ids)),ids);count+=1
        tables[n]=entries
    attempts=[];lookups=0
    for alpha in (0,1,2):
        target=add(gap(2),scale(delta(),alpha));best=None;before=lookups
        for size in range(5):
            a=size//2;b=size-a
            for v,left in tables[a].items():
                right=tables[b].get(add(target,scale(v,-1)));lookups+=1
                if right is not None:
                    ids=tuple(sorted((*left,*right)))
                    if best is None or ids<best:best=ids
            if best is not None:break
        attempts.append({'alpha':alpha,'found':best is not None,'lookups':lookups-before})
        if best is not None:
            chosen=tuple(terms[i] for i in best);verify_local(alpha,chosen)
            return {'alpha':alpha,'terms':chosen,'grammar_terms':len(terms),
                    'partial_combinations':count,'distinct_partial_vectors':sum(map(len,tables.values())),
                    'lookups':lookups,'attempts':attempts}
    raise AssertionError('no decomposition in registered grammar')


def remap(t,left,right):
    kind,a,b,c=t
    def f(m):return (m&7)|(left if m&C1 else 0)|(right if m&C2 else 0)
    return atom(kind,f(a),f(b),f(c))


def lift(k,local):
    """Compose the frozen local certificate via a prefix split."""
    if k<2:raise ValueError('at least two conditioning variables')
    verify_local(local['alpha'],local['terms'])
    terms=Counter(local['terms'])
    for c in cs(k)[2:]:
        left=c-C1 # sum of preceding conditioning bits
        terms.update(remap(t,left,c) for t in local['terms'])
        terms[info(A,B,Z|left)]-=1
        terms[entropy(Z,left)]-=1
    if any(n<0 for n in terms.values()):raise ValueError('local identity not compositional under registered split')
    result=tuple(sorted((t,n) for t,n in terms.items() if n))
    if add(*(scale(vector(t),n) for t,n in result))!=add(gap(k),scale(delta(),local['alpha']*(k-1))):
        raise ValueError('lift coefficient mismatch')
    return result


def factor(v,values):
    out=Fraction(1)
    for m,c in v:out*=values(m)**c
    return out


def additive(v,values):return sum(c*values(m) for m,c in v)


def common_labels(rows):
    parents=list(range(len(rows)))
    def find(x):
        while parents[x]!=x:
            parents[x]=parents[parents[x]];x=parents[x]
        return x
    for j in (0,1):
        seen={}
        for i,row in enumerate(rows):
            val=row[j]
            if val in seen:parents[find(i)]=find(seen[val])
            else:seen[val]=i
    z=tuple(find(i) for i in range(len(rows)))
    for j in (0,1):
        assert all(rows[i][j]!=rows[l][j] or z[i]==z[l] for i in range(len(rows)) for l in range(len(rows)))
    return tuple((r[0],r[1],z[i],*r[2:]) for i,r in enumerate(rows))


def entropy_values(rows):
    rows=common_labels(rows);N=len(rows)
    @lru_cache(None)
    def value(m):
        counts=Counter(tuple(x for i,x in enumerate(r) if m>>i&1) for r in rows)
        denominator=1
        for n in counts.values():denominator*=n**n
        return Fraction(N**N,denominator)
    return value,rows


def rank(rows,p,n):
    echelon={}
    for r in rows:
        v=[a%p for a in r]
        for i,w in sorted(echelon.items()):
            a=v[i]
            if a:v=[(x-a*y)%p for x,y in zip(v,w)]
        if any(v):
            i=next(i for i,x in enumerate(v) if x);inv=pow(v[i],-1,p)
            echelon[i]=[(a*inv)%p for a in v]
    return len(echelon)


def span(rows,p,n):
    out={(0,)*n}
    for r in rows:out={tuple((a+c*b)%p for a,b in zip(v,r)) for v in out for c in range(p)}
    return out


def rank_values(rows,p,n):
    a,b=map(lambda x:span(x,p,n),rows[:2])
    z=sorted(a&b);data=(rows[0],rows[1],z,*rows[2:])
    @lru_cache(None)
    def value(m):
        return rank((r for i,v in enumerate(data) if m>>i&1 for r in v),p,n)
    if value(A|Z)!=value(A) or value(B|Z)!=value(B) or value(Z)!=value(A)+value(B)-value(A|B):
        raise AssertionError('invalid intersection interpretation')
    return value


def sign(x,one):return 'positive' if x>one else 'negative' if x<one else 'zero'


def check_model(k,local,terms,values,multiplicative):
    # Evaluate raw entropy/rank vectors, not the normalized discovery vectors.
    ev=factor if multiplicative else additive
    one=1 if multiplicative else 0
    rawg=ev(gap(k,False),values);d=ev(delta(False),values)
    rhs=ev(add(*(scale(vector(t,False),n) for t,n in terms)),values)
    coef=local['alpha']*(k-1)
    corrected=rawg*d**coef if multiplicative else rawg+coef*d
    if values(A|Z)!=values(A) or values(B|Z)!=values(B):raise AssertionError('missing common-part premise')
    if d<one or rhs<one or corrected!=rhs:raise AssertionError('defect certificate failure')
    zeros=True
    for t,n in terms:
        v=ev(vector(t,False),values)
        if n<=0 or v<one:raise AssertionError('negative residual')
        zeros=zeros and v==one
    if zeros!=(corrected==one):raise AssertionError('equality condition failed')
    if d==one and rawg<one:raise AssertionError('full common info violation')
    return {'gap':sign(rawg,one),'deficit':sign(d,one),'bound_equal':corrected==one,
            'positive_deficit_saturation':d>one and corrected==one}


def accumulate(counts,result):
    counts['models']+=1
    counts['gap_'+result['gap']]+=1
    counts['deficit_'+result['deficit']]+=1
    counts['bound_equal']+=result['bound_equal']
    counts['positive_deficit_saturation']+=result['positive_deficit_saturation']


def evaluate(local):
    rng=Random(101);families=[];sharp=[]
    for k in range(2,7):
        terms=lift(k,local)
        for p,n in ((2,4),(3,3)):
            counts=Counter()
            for _ in range(64):
                rows=[tuple(tuple(rng.randrange(p) for _ in range(n)) for _ in range(rng.randrange(n+1))) for _ in range(k+2)]
                accumulate(counts,check_model(k,local,terms,rank_values(rows,p,n),False))
            families.append({'family':f'GF({p})^{n}','k':k,'counts':dict(counts)})
        counts=Counter()
        for i in range(128):
            rows=[]
            for j in range(12):
                a,b=rng.randrange(3),rng.randrange(3)
                if i<64:a,b=(j%2,a),(j%2,b)
                rows.append((a,b,*(rng.randrange(3) for _ in range(k))))
            v,_=entropy_values(rows)
            accumulate(counts,check_model(k,local,terms,v,True))
        families.append({'family':'discrete_entropy','k':k,'counts':dict(counts)})
        witnesses=[]
        for a in range(2,k+1):
            for b in range(1,a):
                rows=[(int(sum(bits)>=a),int(sum(bits)>=b),*bits) for bits in product((0,1),repeat=k)]
                v,_=entropy_values(rows);r=check_model(k,local,terms,v,True)
                if r['positive_deficit_saturation']:witnesses.append([a,b])
        sharp.append({'k':k,'threshold_pairs':k*(k-1)//2,'saturating_thresholds':witnesses})
    return families,sharp


def run():
    local=discover();families,sharp=evaluate(local)
    dfz=[(0,0,0,0),(1,1,1,1),(0,1,0,1),(0,1,1,0)]
    values,_=entropy_values(dfz);control=check_model(2,local,lift(2,local),values,True)
    # Test an unrelated Z: A=B=constant, C's constant, Z fair.
    # The raw formula then fails; shared determinism is a genuine premise.
    rows=[(0,0,0,0,0),(0,0,1,0,0)]
    def unrelated(m):
        counts=Counter(tuple(x for i,x in enumerate(r) if m>>i&1) for r in rows)
        den=1
        for n in counts.values():den*=n**n
        return Fraction(4,den)
    raw=add(gap(2,False),scale(delta(False),local['alpha']))
    rhs=add(*(scale(vector(t,False),n) for t,n in lift(2,local)))
    negative=factor(raw,unrelated)!=factor(rhs,unrelated)
    if not negative or control['gap']!='negative' or not all(x['saturating_thresholds'] for x in sharp):
        raise AssertionError('negative or sharpness control failed')
    return {'status':'development_transfer','local':local,
            'lifts':[{'k':k,'terms':lift(k,local)} for k in range(2,7)],
            'families':families,'sharpness':sharp,'dfz_control':control,
            'missing_determinism_rejected':negative,'novelty_claim':False}


def lean_source(local):
    """Use raw expressions; every used normalization is an explicit local premise."""
    def render(v):
        return ' + '.join(f'({c} : Int) * h {m}' for m,c in v) or '0'
    out=['import Lean','set_option autoImplicit false','set_option maxHeartbeats 200000']
    for k in range(2,7):
        lhs=add(gap(k,False),scale(delta(False),local['alpha']*(k-1)))
        rhs=add(*(scale(vector(t,False),n) for t,n in lift(k,local)))
        masks=sorted({m for m,_ in (*lhs,*rhs) if m&Z and m&(A|B)})
        premises=' '.join(f'(d{m} : h {m} = h {m&~Z})' for m in masks)
        out.extend([f'theorem m10u_k{k} (h : Nat → Int) {premises} :',
                    f'    {render(lhs)} = {render(rhs)} := by omega',
                    f'#print axioms m10u_k{k}'])
    out.extend(['theorem m10u_compose (g gp pair mid corr localCorr res pairRes split1 split2 : Int)',
        '    (hg : gp = g + pair - mid) (h1 : g + corr = res)',
        '    (h2 : pair + localCorr = pairRes)',
        '    (hm : mid = split1 + split2) :',
        '    gp + corr + localCorr = res + pairRes - split1 - split2 := by omega',
        '#print axioms m10u_compose'])
    return '\n'.join(out)+'\n'


def main():
    p=argparse.ArgumentParser();p.add_argument('out',type=Path);p.add_argument('--lean-out',type=Path);a=p.parse_args()
    r=run();a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2)+'\n')
    if a.lean_out:a.lean_out.parent.mkdir(parents=True,exist_ok=True);a.lean_out.write_text(lean_source(r['local']))
    print(json.dumps(r,indent=2))


if __name__=='__main__':main()
