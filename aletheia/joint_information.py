"""Joint common-information projection: LP proposes; exact rational arithmetic checks."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations
from math import lcm
from pathlib import Path
from random import Random
import json
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from . import common_information as ci

A,B,C,D,E,Z,Y=1,2,4,8,16,32,64
BASE=31
TARGETS=('18','20')


def v(*terms):
    d=Counter()
    for m,c in terms:
        if m:d[m]+=c
    return tuple(sorted((m,c) for m,c in d.items() if c))


def plus(*rows):return v(*(term for row in rows for term in row))
def times(row,k):return v(*((m,c*k) for m,c in row))
def H(a,b=0):return v((a|b,1),(b,-1))
def I(a,b,c=0):return v((a|c,1),(b|c,1),(a|b|c,-1),(c,-1))
def dot(row,values):return sum(c*values[m-1] for m,c in row)


def target(name,corrected=False):
    rhs=(I(B,C),I(A,B,D),I(A,C,D),I(B,D,E),I(C,D,E),I(A,E)) if name=='18' else (
        I(B,C),I(B,D),I(A,C,D),I(A,B,E),I(A,E,B),I(C,D,E),I(B,E,C|D)) if name=='20' else None
    if rhs is None:raise ValueError('unknown target')
    return plus(*rhs,times(H(Z),-1),times(H(Y),-1)) if corrected else plus(*rhs,times(I(A,B),-1),times(I(A,C),-1))


@lru_cache(None)
def shannon(n):
    full=(1<<n)-1;bits=tuple(1<<i for i in range(n))
    rows=[H(a,full^a) for a in bits]
    for a,b in combinations(bits,2):
        rest=full^(a|b);s=rest
        while True:
            rows.append(I(a,b,s))
            if not s:break
            s=(s-1)&rest
    return tuple(sorted(set(rows)))


def ing(a,b,c,d):
    return plus(I(a,b,c),I(a,b,d),I(c,d),times(I(a,b),-1))


@lru_cache(None)
def ingleton():
    rows=set()
    for a,b,c,d,e in permutations((A,B,C,D,E)):
        rows.update((ing(a,b,c,d),ing(a,b,c,d|e),ing(a,b|c,d,e),
                     ing(a|b,a|c,a|d,a|e)))
    return tuple(sorted(rows))


@lru_cache(None)
def pairs():
    return tuple((a,b) for a,b in combinations(range(1,32),2) if a&b not in (a,b))


def requirements(a,b,z,full=True):
    rows=[H(z,a),H(z,b)]
    if full:rows.append(plus(H(z),times(I(a,b),-1)))
    return rows


def matrix(rows,n):
    i=[];j=[];data=[]
    for k,row in enumerate(rows):
        for m,c in row:
            if not 1<=m<=n:raise ValueError('coordinate outside matrix')
            i.append(k);j.append(m-1);data.append(float(c))
    return coo_matrix((data,(i,j)),shape=(len(rows),n)).tocsc()


def rational(x):return Q(float(x)).limit_denominator(10000)


def integers(values):
    den=lcm(*(x.denominator for x in values))
    return [int(x*den) for x in values],den


def embed(row,block):
    return v(*((m if m<=BASE else BASE+32*block+(m-BASE),c) for m,c in row))


@lru_cache(None)
def system(mode):
    rows=list(shannon(5));eq=[H(BASE)];n=BASE;extensions=[]
    if mode!='S':rows.extend(ingleton())
    if mode=='J':
        rows.extend(shannon(7));eq.extend(requirements(A,B,Z)+requirements(A,C,Y));n=127
    elif mode in ('P2','Pall'):
        extensions=((A,B),(A,C)) if mode=='P2' else pairs()
        for block,(a,b) in enumerate(extensions):
            rows.extend(embed(row,block) for row in shannon(6) if any(m>BASE for m,c in row))
            eq.extend(embed(row,block) for row in requirements(a,b,Z))
        n=BASE+32*len(extensions)
    elif mode not in ('S','SI'):raise ValueError('bad mode')
    # Preserve deterministic row order for solver/certificate reproduction.
    return tuple(dict.fromkeys(rows)),tuple(eq),n,tuple(extensions)


def verify_primal(mode,name,values,den):
    if type(den) is not int or den<=0 or any(type(x) is not int for x in values):raise ValueError('noninteger witness')
    rows,eq,n,_=system(mode)
    if len(values)!=n or dot(eq[0],values)!=den or any(dot(r,values)<0 for r in rows) or any(dot(r,values)!=0 for r in eq[1:]):
        raise ValueError('invalid primal certificate')
    return Q(dot(target(name),values),den)


def solve(mode,name):
    rows,eq,n,ext=system(mode)
    obj=np.zeros(n)
    for m,c in target(name):obj[m-1]=c
    result=linprog(obj,A_ub=-matrix(rows,n),b_ub=np.zeros(len(rows)),
                   A_eq=matrix(eq,n),b_eq=[1]+[0]*(len(eq)-1),bounds=(None,None),
                   method='highs',options={'time_limit':120})
    out={'mode':mode,'target':name,'variables':n,'inequalities':len(rows),
         'equalities':len(eq),'extension_count':len(ext),'solver_status':int(result.status)}
    if not result.success:
        return {**out,'status':'unresolved','reason':str(result.message)}
    vals,den=integers([rational(x) for x in result.x])
    try:
        value=verify_primal(mode,name,vals,den)
    except ValueError as e:
        return {**out,'status':'unresolved','reason':str(e)}
    # Dual optimum certificate: target = nonnegative Shannon/etc + equality multipliers.
    # SciPy marginals for -M x <=0 are nonpositive.
    mult=[rational(-x) for x in result.ineqlin.marginals]
    emult=[rational(x) for x in result.eqlin.marginals]
    lhs=plus(*(times(r,k) for r,k in zip(rows,mult) if k),*(times(r,k) for r,k in zip(eq,emult) if k))
    optimal=all(x>=0 for x in mult) and lhs==target(name) and emult[0]==value
    out.update(status='exact_witness',value=str(value),denominator=den,values=vals,
        optimum_certified=optimal,dual_inequalities=[[i,str(x)] for i,x in enumerate(mult) if x] if optimal else [],
        dual_equalities=[[i,str(x)] for i,x in enumerate(emult) if x] if optimal else [])
    return out


def verify_dual(mode,name,report):
    rows,eq,_,_=system(mode)
    a=[(i,Q(x)) for i,x in report['dual_inequalities']]
    b=[(i,Q(x)) for i,x in report['dual_equalities']]
    if any(not 0<=i<len(rows) or x<0 for i,x in a) or any(not 0<=i<len(eq) for i,x in b):
        raise ValueError('bad dual')
    if plus(*(times(rows[i],x) for i,x in a),*(times(eq[i],x) for i,x in b))!=target(name):
        raise ValueError('dual identity mismatch')
    return sum(x for i,x in b if i==0)


def certificate(name):
    rows=shannon(7);eq=tuple(requirements(A,B,Z,False)+requirements(A,C,Y,False))
    allrows=rows+eq;obj=np.zeros(127)
    for m,c in target(name,True):obj[m-1]=c
    result=linprog([1]*len(rows)+[0]*len(eq),A_eq=matrix(allrows,127).T,
                   b_eq=obj,bounds=[(0,None)]*len(rows)+[(None,None)]*len(eq),
                   method='highs',options={'time_limit':120})
    if not result.success:return {'status':'unresolved','reason':str(result.message)}
    w=[rational(x) for x in result.x]
    cert={'status':'certified','target':name,
          'terms':[[i,str(x)] for i,x in enumerate(w[:len(rows)]) if x],
          'determinism':[[i,str(x)] for i,x in enumerate(w[len(rows):]) if x]}
    verify_certificate(name,cert);return cert


def verify_certificate(name,cert):
    rows=shannon(7);eq=tuple(requirements(A,B,Z,False)+requirements(A,C,Y,False))
    a=[(i,Q(x)) for i,x in cert['terms']];b=[(i,Q(x)) for i,x in cert['determinism']]
    if any(type(i) is not int or not 0<=i<len(rows) or x<0 for i,x in a) or any(type(i) is not int or not 0<=i<len(eq) for i,x in b):
        raise ValueError('invalid certificate coefficients')
    if plus(*(times(rows[i],x) for i,x in a),*(times(eq[i],x) for i,x in b))!=target(name,True):
        raise ValueError('invalid coefficient identity')
    return True


def rank_table(groups,p,n):
    a,b,c=map(lambda x:ci.span(x,p,n),groups[:3])
    data=(*groups,sorted(a&b),sorted(a&c))
    return [ci.rank((r for i,g in enumerate(data) if m>>i&1 for r in g),p,n) for m in range(1,128)]


def entropy_table(rows):
    ab=ci.common_labels(rows)
    ac=ci.common_labels([(r[0],r[2],r[1],r[3],r[4]) for r in rows])
    data=[(*r,ab[i][2],ac[i][2]) for i,r in enumerate(rows)]
    N=len(rows);values=[]
    for m in range(1,128):
        counts=Counter(tuple(x for j,x in enumerate(r) if m>>j&1) for r in data)
        den=1
        for n in counts.values():den*=n**n
        values.append(Q(N**N,den))
    return values


def exp_dot(row,values):
    z=Q(1)
    for m,c in row:z*=values[m-1]**c
    return z


def transfer(certs):
    rng=Random(131);out=[]
    for family,p,n in [('GF2',2,4),('GF3',3,3),('entropy',0,0)]:
        counts=Counter()
        for i in range(64):
            if p:
                groups=[tuple(tuple(rng.randrange(p) for _ in range(n)) for _ in range(rng.randrange(n+1))) for _ in range(5)]
                values=rank_table(groups,p,n);ev=dot;zero=0
            else:
                rows=[]
                for j in range(12):
                    a,b,c=[rng.randrange(3) for _ in range(3)]
                    if i<32:a,b,c=(j%2,a),(j%2,b),(j%2,c)
                    rows.append((a,b,c,rng.randrange(3),rng.randrange(3)))
                values=entropy_table(rows);ev=exp_dot;zero=1
            assert all(ev(r,values)==zero for r in requirements(A,B,Z,False)+requirements(A,C,Y,False))
            if p:assert all(ev(r,values)==0 for r in requirements(A,B,Z)+requirements(A,C,Y))
            for name,cert in certs.items():
                if cert['status']!='certified':continue
                assert ev(target(name,True),values)>=zero
                rows=shannon(7)
                # Exact verification uses the multiplied integer certificate,
                # so rational exponents are never approximated.
                den=lcm(*(Q(x).denominator for _,x in cert['terms']))
                res=plus(*(times(rows[j],int(Q(x)*den)) for j,x in cert['terms']))
                assert ev(times(target(name,True),den),values)==ev(res,values)
                counts['checks']+=1
                counts['corrected_zero']+=ev(target(name,True),values)==zero
                counts['raw_negative']+=ev(target(name),values)<zero
            counts['models']+=1
        out.append({'family':family,**counts})
    return out


def run():
    certs={name:certificate(name) for name in TARGETS}
    if not all(x['status']=='certified' for x in certs.values()):
        return {'status':'unresolved','certificates':certs}
    results=[]
    for name in TARGETS:
        for mode in ('S','SI','P2','Pall','J'):
            r=solve(mode,name)
            if r['status']=='exact_witness':
                assert verify_primal(mode,name,r['values'],r['denominator'])==Q(r['value'])
                if r['optimum_certified']:assert verify_dual(mode,name,r)==Q(r['value'])
            results.append(r)
            print(json.dumps({k:v for k,v in r.items() if k not in ('values','dual_inequalities','dual_equalities')}),flush=True)
    complete=all(r['status']=='exact_witness' and r['optimum_certified'] for r in results)
    return {'status':'development' if complete else 'unresolved','pairs':len(pairs()),'shannon5':len(shannon(5)),
            'ingleton5':len(ingleton()),'shannon7':len(shannon(7)),
            'certificates':certs,'results':results,'transfer':transfer(certs)}


def lean_source(certs):
    def expr(row):
        return ' + '.join(f'({c} : Int) * h {m}' for m,c in row) or '0'
    out=['import Lean','set_option autoImplicit false','set_option maxHeartbeats 400000']
    for name,cert in certs.items():
        verify_certificate(name,cert)
        rows=shannon(7);eq=tuple(requirements(A,B,Z,False)+requirements(A,C,Y,False))
        den=lcm(*(Q(x).denominator for _,x in cert['terms']+cert['determinism']))
        premises=' '.join(f'(s{k} : 0 ≤ {expr(rows[i])})' for k,(i,x) in enumerate(cert['terms']))
        premises+=' '+' '.join(f'(d{k} : {expr(eq[i])} = 0)' for k,(i,x) in enumerate(cert['determinism']))
        out.extend([f'theorem m10v_dfz{name} (h : Nat → Int) {premises} :',
                    f'    0 ≤ {expr(times(target(name,True),den))} := by omega',
                    f'#print axioms m10v_dfz{name}'])
    return '\n'.join(out)+'\n'


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path);parser.add_argument('--lean-out',type=Path)
    a=parser.parse_args()
    r=run();a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2)+'\n')
    if a.lean_out and r['status']=='development':
        a.lean_out.parent.mkdir(parents=True,exist_ok=True);a.lean_out.write_text(lean_source(r['certificates']))
    print(json.dumps({k:v for k,v in r.items() if k!='results'},indent=2))
    if r['status']!='development':raise SystemExit(1)


if __name__=='__main__':main()
