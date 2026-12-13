"""Exact certificates of weighted fixed-interface retention (M11-C)."""
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random
from collections import Counter
import json
import numpy as np
from scipy.optimize import linprog
from sympy import Matrix


def mm(A,B,tropical=False):
    if tropical:
        return [[max((a+b for a,b in zip(row,col) if a is not None and b is not None),default=None)
                 for col in zip(*B)] for row in A]
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]


def validate_matrix(A,tropical=False):
    if not A or not A[0] or any(len(row)!=len(A[0]) for row in A):
        raise ValueError('invalid matrix shape')
    if any(not (a is None or type(a) is int) if tropical else not (type(a) in (int,Q) and a>=0)
           for row in A for a in row):
        raise ValueError('invalid matrix entry')


def system(A):
    validate_matrix(A)
    m,r=len(A),len(A[0]); D=[]; b=[]
    for i,j in product(range(m),range(r)):
        row=[A[i][k]*A[l][j] for k,l in product(range(r),range(m))]
        D.extend([row+[0],[-x for x in row]+[A[i][j]]]);b.extend([A[i][j],0])
    D.append([0]*(r*m)+[1]);b.append(1)
    return D,b


def verify(A,x,y):
    D,b=system(A); n=len(D[0]); dot=lambda a,b:sum(i*j for i,j in zip(a,b))
    if len(x)!=n or len(y)!=len(b) or any(type(a) not in (int,Q) for a in (*x,*y)) or min(x)<0 or min(y)<0:
        raise ValueError('invalid certificate shape or sign')
    if any(dot(row,x)>v for row,v in zip(D,b)) or any(dot(col,y)<int(i==n-1) for i,col in enumerate(zip(*D))) or dot(b,y)!=x[-1]:
        raise ValueError('invalid primal/dual certificate')
    return True


def retention(A):
    D,b=system(A);n=len(D[0]);m,r=len(A),len(A[0])
    res=linprog([0]*(n-1)+[-1],A_ub=np.array(D,float),b_ub=np.array(b,float),bounds=(0,None),method='highs',options={'time_limit':20})
    if not res.success:raise ValueError('unresolved LP')
    x=[Q(float(z)).limit_denominator(1_000_000) for z in res.x];y=[Q(float(-z)).limit_denominator(1_000_000) for z in res.ineqlin.marginals]
    verify(A,x,y)
    return x[-1],[x[k*m:(k+1)*m] for k in range(r)],x,y


def monomial(A):
    rank=Matrix(A).rank()
    if not rank:return True
    for I in combinations(range(len(A)),rank):
        for J in combinations(range(len(A[0])),rank):
            if all(sum(A[i][j]>0 for j in J)==1 for i in I) and all(sum(A[i][j]>0 for i in I)==1 for j in J):return True
    return False


def tropical(A):
    validate_matrix(A,True)
    m,r=len(A),len(A[0]);H=[]
    for k in range(r):
        row=[]
        for l in range(m):
            C=[(A[i][j],A[i][k],A[l][j]) for i,j in product(range(m),range(r)) if A[i][k] is not None and A[l][j] is not None]
            row.append(None if not C or any(a is None for a,b,c in C) else min(a-b-c for a,b,c in C))
        H.append(row)
    return H,mm(mm(A,H,True),A,True)


def leq(a,b):return a is None or (b is not None and a<=b)


def deficit(A,R):
    if any(a is not None and b is None for ar,br in zip(A,R) for a,b in zip(ar,br)):return None
    return max((a-b for ar,br in zip(A,R) for a,b in zip(ar,br) if a is not None),default=0)


def check_bound(M,R,value,t=False):
    for a,b in zip(sum(M,[]),sum(R,[])):
        if t:
            assert leq(b,a) and (value is None or a is None or (b is not None and b>=a-value))
        else:assert value*a<=b<=a


def run():
    rng=Random(361);neg=[];trop=[];hist=Counter();thist=Counter();chains=[]
    for A in [[[a,b],[c,d]] for a,b,c,d in product(range(3),repeat=4)]+[[[rng.randrange(4) for _ in range(3)] for _ in range(3)] for _ in range(64)]:
        z,H,x,y=retention(A);assert (z==1)==monomial(A);check_bound(A,mm(mm(A,H),A),z);neg.append((A,z,H));hist[str(z)]+=1
    for a,b,c,d in product((None,0,1),repeat=4):
        A=[[a,b],[c,d]];H,R=tropical(A);z=deficit(A,R);check_bound(A,R,z,True)
        for hs in product((None,-2,-1,0,1),repeat=4):
            S=mm(mm(A,[list(hs[:2]),list(hs[2:])],True),A,True)
            if all(leq(s,a) for s,a in zip(sum(S,[]),sum(A,[]))):assert all(leq(s,b) for s,b in zip(sum(S,[]),sum(R,[])))
        trop.append((A,z,H));thist[str(z)]+=1
    for n in range(1,9):
        A=[[int(i<=j) for j in range(n)] for i in range(n)];z,H,x,y=retention(A);assert z==Q(1,n)
        T=[[0 if a else None for a in row] for row in A];K,R=tropical(T);assert R==T
        assert mm(T,T,True)==T
        assert all(int(a>0)==b for a,b in zip(sum(mm(A,A),[]),sum(A,[])))
        chains.append({'n':n,'alpha':str(z),'tropical_deficit':0,'boolean_exact':True})
    tests={}
    for name,corpus,t in [('nonnegative',neg,False),('tropical',trop,True)]:
        draw=Random(719 if t else 718);rand=lambda m,n:[[draw.choice((None,-1,0,1)) if t else draw.randrange(4) for _ in range(n)] for _ in range(m)]
        for A,z,H in draw.choices(corpus,k=16):
            M=mm(A,rand(len(A[0]),3),t);check_bound(M,mm(mm(A,H,t),M,t),z,t)
        for A,z,H in draw.choices(corpus,k=16):
            B=rand(2,3);C=rand(len(A[0]),2);P=mm(C,B,t);U=mm(A,C,t);M=mm(A,P,t);assert M==mm(U,B,t)
            J=mm(H,U,t);check_bound(M,mm(mm(A,J,t),B,t),z,t)
        tests[name]=32
    A=[[1,1],[0,1]];z,H,x,y=retention(A);assert z==Q(1,2)
    for a,b in [(x[:-1]+[Q(1)],y),(x,[Q(0)]*len(y))]:
        try:verify(A,a,b)
        except ValueError:pass
        else:raise AssertionError('corruption accepted')
    return {'nonnegative':{'cases':len(neg),'histogram':dict(sorted(hist.items())),'exact':hist['1']},'tropical':{'cases':len(trop),'histogram':dict(sorted(thist.items())),'exact':thist['0'],'brute_candidates':81*625},'chains':chains,'transfer_tests':tests,'controls':'passed','status':'development'}

if __name__=='__main__':print(json.dumps(run(),indent=2))
