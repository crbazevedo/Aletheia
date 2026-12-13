from fractions import Fraction as F
from itertools import product
import json
import numpy as np
from scipy.optimize import linprog

def effects(p):
    return [(F(1),s*p,F(0)) for s in [-1,1]]+[(F(1),F(0),s*p) for s in [-1,1]]
def tests(p,q):
    return list(product(effects(F(1)),effects(q)))+list(product(effects(p),effects(F(1))))
def violation(p,q):
    if max(p,q)==1:
        return F(0),F(-1),F(0),F(0)
    u=(1-q)/q; v=(1-p)/p
    r=(2+min(u,v))/(1+1/u+1/v)
    a=r/u-1; b=r/v-1; c=-1-a-b-r
    return r,a,b,c

def check(p,q):
    r,a,b,c=violation(p,q)
    M=[[F(1),b,F(0)],[a,c,F(0)],[F(0),F(0),F(0)]]
    vals=[sum(f[i]*M[i][j]*g[j] for i,j in product(range(3),repeat=2)) for f,g in tests(p,q)]
    assert min(vals)>=0 and 1+a+b+c==-r
    if max(p,q)<1:
        u=(1-q)/q; v=(1-p)/p
        assert r==(2+min(u,v))/(1+1/u+1/v)
        assert -1<=a<=1 and -1<=b<=1
    # Numerical comparator solves the full 9-dimensional LP, not reduced ansatz.
    A=np.array([[float(f[i]*g[j]) for i,j in product(range(3),repeat=2)] for f,g in tests(p,q)])
    obj=np.array([int(i<2 and j<2) for i,j in product(range(3),repeat=2)],float)
    eq=np.zeros((1,9)); eq[0,0]=1
    out=linprog(obj,A_ub=-A,b_ub=np.zeros(len(A)),A_eq=eq,b_eq=[1],bounds=[(None,None)]*9,method='highs')
    assert out.success and abs(out.fun+float(r))<1e-8
    return {'p':str(p),'q':str(q),'maximum_negative_full_effect':str(r),'minimum_test_value':str(min(vals)),'lp_abs_error':abs(out.fun+float(r))}

if __name__=='__main__':
    grid=list(map(F,['1/10','1/4','1/2','2/3','3/4','4/5','9/10','1']))
    data=[check(p,q) for p,q in product(grid,repeat=2)]
    print(json.dumps({'cases':len(data),'exact_tests':32*len(data),'max_lp_abs_error':max(x['lp_abs_error'] for x in data),'examples':[x for x in data if (x['p'],x['q']) in [('1/2','1/2'),('4/5','1/2'),('9/10','9/10'),('1','1/2')]]},indent=2))
