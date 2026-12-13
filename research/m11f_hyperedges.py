"""M11-F: exact rational controls for q-ary single-coordinate noisy tests."""
from fractions import Fraction as F
from itertools import product
from math import comb
import json
import numpy as np
import scipy
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
import sympy as sp


def candidates(q,n,R):
    m=q-1; h=R/(m*(R+m-1)); A=R/m
    full=[-h**(j//2) if j%2==0 else A*h**(j//2) for j in range(n+1)]
    star=[F(-1),A]+[F(0)]*(n-1)
    mass=lambda x:sum(comb(n,j)*m**j*v for j,v in enumerate(x))
    a,b=mass(star),mass(full)
    return (star if a<=b else full),min(a,b),('star' if a<b else 'alternating' if a>b else 'tie'),a,b


def full_rows(q,n,R):
    states=list(product(range(q),repeat=n)); idx={s:i for i,s in enumerate(states)}
    rows=[]; types=[]
    for axis in range(n):
        for other in product(range(q),repeat=n-1):
            line=[idx[other[:axis]+(v,)+other[axis:]] for v in range(q)]
            j=sum(v!=0 for v in other)
            for k in range(q):
                rows.append([(v,R if h==k else F(1)) for h,v in enumerate(line)])
                types.append((j,int(k!=0)))
    return states,rows,types


def solve(rows,c):
    ii=[]; jj=[]; vv=[]
    for i,row in enumerate(rows):
        for j,v in row:
            ii.append(i);jj.append(j);vv.append(-float(v))
    A=coo_matrix((vv,(ii,jj)),shape=(len(rows),len(c))).tocsr()
    eq=np.zeros((1,len(c)));eq[0,0]=1
    out=linprog(np.array(c,dtype=float),A_ub=A,b_ub=np.zeros(len(rows)),A_eq=eq,b_eq=[-1],bounds=[(None,None)]*len(c),method='highs')
    assert out.success, out.message
    return out


def layer_dual(q,n,R,mass):
    m=q-1;rows=[]
    for j in range(n):
        rows.extend([[(j,R),(j+1,F(m))],[(j,F(1)),(j+1,R+m-1)]])
    c=[comb(n,j)*m**j for j in range(n+1)]
    out=solve(rows,c)
    supp=[i for i,v in enumerate(out.ineqlin.marginals) if v < -1e-9]
    mat=sp.zeros(n+1,len(supp)+1)
    for j,i in enumerate(supp):
        for k,v in rows[i]: mat[k,j]=sp.Rational(v.numerator,v.denominator)
    mat[0,len(supp)]=1
    sol,params=mat.gauss_jordan_solve(sp.Matrix(c))
    sol=sol.subs({s:0 for s in params})
    coeff=[F(0)]*len(rows)
    for i,v in zip(supp,sol[:-1]): coeff[i]=F(int(v.p),int(v.q))
    z=F(int(sol[-1].p),int(sol[-1].q))
    assert min(coeff)>=0 and -z==mass
    return coeff,z


def check(q,n,R):
    x,M,mode,star,alt=candidates(q,n,R)
    assert M>0
    states,rows,types=full_rows(q,n,R)
    w=[x[sum(t!=0 for t in s)] for s in states]
    assert w[0]==-1 and sum(w)==M
    assert all(sum(w[j]*v for j,v in row)>=0 for row in rows)
    full=solve(rows,[1]*len(w))
    err=abs(full.fun-float(M))
    assert err<=1e-7*max(1,float(M)),(q,n,R,full.fun,M)
    y,z=layer_dual(q,n,R,M)
    # For each orbit of original inequalities, distribute one reduced multiplier.
    c=[F(0)]*len(w); c[0]=z
    for row,(j,k) in zip(rows,types):
        count=n*comb(n-1,j)*(q-1)**(j+k)
        coef=y[2*j+k]/count
        assert coef>=0
        for i,v in row: c[i]+=coef*v
    assert all(v==1 for v in c) and -z==M
    c[0]+=1; assert not all(v==1 for v in c)
    w[0]-=1; assert any(sum(w[j]*v for j,v in row)<0 for row in rows)
    return {'q':q,'n':n,'R':str(R),'mode':mode,'minimum_mass':str(M),'max_negativity':str(1/M),'star_mass':str(star),'alternating_mass':str(alt),'primal_inequalities':len(rows),'dual_coefficients':len(w),'lp_abs_error':err,'layer_dual':[str(v) for v in y],'equality_dual':str(z)}


def ternary_obstruction():
    states,rows,_=full_rows(3,2,F(2))
    w=[F(-1),F(1),F(1),F(1),F(-1,3),F(-1,3),F(1),F(-1,3),F(-1,3)]
    evaluations=[sum(w[j]*v for j,v in row) for row in rows]
    assert min(evaluations)==0 and sum(w)==F(5,3)
    active=[]
    for row,val in zip(rows,evaluations):
        if val==0:
            a=[F(0)]*9
            for j,v in row:a[j]=v
            active.append(a)
    rank=sp.Matrix(active).rank(); assert rank==8
    # In this 3x3 grid the six lines are row0, row1, row2, col0, col1, col2.
    # Restrict compensators to the four positive sites of w, and check rational
    # cover primal/packing dual equality for each demand vector separately.
    lines=[{3*i+j for j in range(3)} for i in range(3)]+[{3*i+j for i in range(3)} for j in range(3)]
    pos=[1,2,3,6]; neg=[max(-v,F(0)) for v in w]
    def demands(y):return [sum(y[i] for i in e)+max(y[i] for i in e) for e in lines]
    def cover(y,z,d):
        b=demands(y)
        assert all(v>=0 for v in z+d)
        assert all(sum(z[j] for j,i in enumerate(pos) if i in e)>=a for e,a in zip(lines,b))
        assert all(sum(d[j] for j,e in enumerate(lines) if i in e)<=1 for i in pos)
        assert sum(z)==sum(a*v for a,v in zip(b,d))
        return sum(z)
    a=cover(neg,[F(1)]*4,[F(1),F(0),F(0),F(1),F(0),F(0)])
    low=[F(int(v<0)) for v in w]; high=[F(int(i==0)) for i in range(9)]
    b=cover(low,[F(3)]*4,[F(0),F(1),F(1),F(0),F(1),F(1)])
    c=cover(high,[F(1)]*4,[F(1),F(0),F(0),F(1),F(0),F(0)])
    layered=b/3+2*c/3
    assert a==4 and layered==F(20,3)
    return {'tensor':[str(v) for v in w],'active_constraints':len(active),'active_rank':rank,'minimum_mass':str(sum(w)),'negative_normalized':str(1/sum(w)),'simultaneous_cover_cost':str(a),'layer_cover_cost':str(layered),'strict_gap':str(layered-a)}


def run():
    cases=[]
    for q in (2,3,4,5):
        for n in range(2,7 if q==2 else 6):
            if q**n>1024:continue
            for R in map(F,['5/4','3/2','2','4','8']): cases.append(check(q,n,R))
    assert len(cases)<=100
    return {'profiles':len(cases),'primal_inequalities':sum(c['primal_inequalities'] for c in cases),'dual_coefficients':sum(c['dual_coefficients'] for c in cases),'regimes':{k:sum(c['mode']==k for c in cases) for k in ['star','alternating','tie']},'max_lp_abs_error':max(c['lp_abs_error'] for c in cases),'corruption_controls':2*len(cases),'ternary':ternary_obstruction(),'versions':{'scipy':scipy.__version__,'numpy':np.__version__,'sympy':sp.__version__},'cases':cases}

if __name__=='__main__':print(json.dumps(run(),indent=2))
