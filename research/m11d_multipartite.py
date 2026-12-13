"""Exact certificates for one-noisy-factor tests; full LP is a comparator."""
from fractions import Fraction as F
from itertools import product
from math import comb
import json
import numpy as np
from scipy.optimize import linprog
import sympy as sp


def edges(n):
    return [(s,s|(1<<i)) for s in range(1<<n) for i in range(n) if not s&(1<<i)]


def threshold(n):
    return F(n-1, 2**n-n-1)


def formula(n,p):
    R=(1+p)/(1-p)
    star=n*R-1
    parity=2**(n-1)*(R-1)
    return R, min(star,parity), 'star' if star<parity else 'parity' if parity<star else 'tie'


def witness(n,R,mode):
    return [F(-1) if s==0 else R if s.bit_count()==1 else F(0) for s in range(1<<n)] if mode=='star' else [R if s.bit_count()%2 else F(-1) for s in range(1<<n)]


def check_primal(w,R,es):
    return all(R*w[s]+w[t]>=0 and w[s]+R*w[t]>=0 for s,t in es)


def rows(d,es,R):
    A=[]
    for s,t in es:
        for a,b in [(R,F(1)),(F(1),R)]:
            row=[F(0)]*d;row[s]=a;row[t]=b;A.append(row)
    return A


def solve(A,c):
    E=np.zeros((1,len(c))); E[0,0]=1
    z=linprog(np.array(c,float),A_ub=-np.array(A,float),b_ub=np.zeros(len(A)),A_eq=E,b_eq=[-1],bounds=[(None,None)]*len(c),method='highs')
    assert z.success,z.message
    return z


def dual_ok(A,c,y,z,m):
    return all(v>=0 for v in y) and all(sum(y[i]*A[i][j] for i in range(len(y)))+(z if j==0 else 0)==c[j] for j in range(len(c))) and -z==m


def recover_dual(A,c,result,m):
    # Solver proposes a support; recover coefficients by exact linear algebra.
    support=[i for i,v in enumerate(result.ineqlin.marginals) if v < -1e-9]
    B=sp.Matrix([[sp.Rational(A[i][j]) for i in support]+[int(j==0)] for j in range(len(c))])
    solution,params=B.gauss_jordan_solve(sp.Matrix(c))
    if params.rows:
        solution=solution.subs({v:0 for v in params})
    yy=[F(0)]*len(A)
    for i,v in zip(support,solution[:-1]): yy[i]=F(int(v.p),int(v.q))
    zz=solution[-1];z=F(int(zz.p),int(zz.q))
    assert dual_ok(A,c,yy,z,m)
    return yy,z


def check(n,p):
    R,m,mode=formula(n,p);es=edges(n);w=witness(n,R,mode)
    assert w[0]==-1 and sum(w)==m and check_primal(w,R,es)
    full=solve(rows(len(w),es,R),[1]*len(w))
    assert abs(full.fun-float(m)) <= 1e-7*max(1,float(m)),(n,p,full.fun,m)
    layers=rows(n+1,[(j,j+1) for j in range(n)],R);c=[comb(n,j) for j in range(n+1)]
    reduced=solve(layers,c);y,z=recover_dual(layers,c,reduced,m)
    assert not dual_ok(layers,c,y,z+1,m)
    # Lift layer multipliers to individual cube edges and independently check
    # every full variable's dual coefficient without a dense rational matrix.
    coeff=[F(0)]*len(w);coeff[0]=z
    for s,t in es:
        j=s.bit_count();count=comb(n,j)*(n-j)
        a,b=y[2*j]/count,y[2*j+1]/count
        assert min(a,b)>=0
        coeff[s]+=R*a+b;coeff[t]+=a+R*b
    assert all(v==1 for v in coeff) and -z==m
    if mode=='tie':
        assert sum(witness(n,R,'star'))==sum(witness(n,R,'parity'))==m
    bad=w.copy();bad[0]-=1
    assert not check_primal(bad,R,es)
    return {'n':n,'p':str(p),'mode':mode,'min_mass':str(m),'max_negativity':str(1/m),'primal_inequalities':2*len(es),'dual_coefficients':len(w),'lp_abs_error':abs(full.fun-float(m)),'layer_dual':[str(v) for v in y],'equality_dual':str(z)}


def nonbit_controls():
    # Effects on a pair of perfectly distinguishable normalized states.
    # Square: (1,±x), (1,±y); qubit: Pauli ±X,±Y,±Z, and tilted
    # Bloch direction (3/5,0,4/5) and its negative. Effects are scaled by 1/2.
    # Build from actual spatial directions instead of using binary coordinates directly.
    directions={'square':[(1,0),(-1,0),(0,1),(0,-1)],
                'qubit':[(0,0,1),(0,0,-1),(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(F(3,5),0,F(4,5)),(-F(3,5),0,-F(4,5))]}
    reports=[]
    for name,ds in directions.items():
        axis=0 if name=='square' else 2
        vals=[((1+F(d[axis]))/2,(1-F(d[axis]))/2) for d in ds]
        for p in (F(1,4),F(3,4)):
            R,m,mode=formula(3,p);w=[v/m for v in witness(3,R,mode)]
            assert sum(w)==1
            count=0
            for noisy in range(3):
                for fs in product(vals,repeat=3):
                    fs=list(fs);a,b=fs[noisy];fs[noisy]=(p*a+(1-p)*(a+b)/2,p*b+(1-p)*(a+b)/2)
                    v=sum(w[s]*fs[0][s&1]*fs[1][(s>>1)&1]*fs[2][(s>>2)&1] for s in range(8))
                    assert v>=0;count+=1
            assert w[0]==-1/m
            reports.append({'family':name,'p':str(p),'tests':count,'target':str(w[0])})
    return reports


def run():
    records=[]
    for n in range(2,9):
        ps=set(map(F,['1/20','1/10','1/4','1/2','3/4','9/10','19/20']))
        if n>=3:
            t=threshold(n);ps.update(x for x in (t,t-F(1,1000),t+F(1,1000)) if 0<x<1)
        for p in sorted(ps): records.append(check(n,p))
    assert len(records)<=70
    # At p=1 each noisy pair inequality reduces to nonnegativity of its endpoints.
    for n in range(2,9):
        es=edges(n); good=[F(int(s==1)) for s in range(1<<n)]
        bad=good.copy(); bad[0]=-1; bad[1]=2
        def at_p1(w): return all(2*w[s]+0*w[t]>=0 and 0*w[s]+2*w[t]>=0 for s,t in es)
        assert sum(good)==sum(bad)==1 and good[0]==0
        assert at_p1(good) and not at_p1(bad)
    nonbit=nonbit_controls()
    return {'profiles':len(records),'primal_inequalities':sum(x['primal_inequalities'] for x in records),
            'dual_coefficients':sum(x['dual_coefficients'] for x in records),
            'max_lp_abs_error':max(x['lp_abs_error'] for x in records),
            'regimes':{mode:sum(x['mode']==mode for x in records) for mode in ('star','parity','tie')},
            'nonbit_controls':nonbit,'nonbit_tests':sum(x['tests'] for x in nonbit),'corrupted_primal_and_dual_rejected':2*len(records),
            'p1_boundary_cases':7,'records':records}

if __name__=='__main__': print(json.dumps(run(),indent=2))
