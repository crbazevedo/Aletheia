"""Target-free separation of homogeneous rational projected polyhedral cones.

The caller supplies inequalities r.x >= 0, equalities e.x = 0, and a fixed
base point; no target inequality is an input. LP proposes; exact checks decide.
"""
from fractions import Fraction as Q
from functools import reduce
from math import gcd,lcm
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import vstack
from .joint_information import plus,times,dot,matrix


def rational(x):
    return Q(float(x)).limit_denominator(100000)


def solve(c,**kwargs):
    return linprog(c,method='highs',options={'time_limit':20},**kwargs)


def rules(rows,eq):
    eq=tuple(eq)
    return tuple(rows)+eq+tuple(times(r,-1) for r in eq)


def verify(rows,eq,n,base,result):
    rows=tuple(rows);eq=tuple(eq)
    base=tuple(map(Q,base));k=len(base)
    if not 0<k<n:raise ValueError('bad base dimension')
    rr=rules(rows,eq)
    if result['status']=='separated':
        cut=tuple(tuple(x) for x in result['cut'])
        if not cut or any(type(m) is not int or not 1<=m<=k or type(c) is not int for m,c in cut):
            raise ValueError('bad projected coefficients')
        cert=[(i,Q(c)) for i,c in result['certificate']]
        if any(type(i) is not int or not 0<=i<len(rr) or c<0 for i,c in cert):
            raise ValueError('invalid multipliers')
        if plus(*(times(rr[i],c) for i,c in cert))!=cut or dot(cut,base)>=0 or Q(result['gap'])!=dot(cut,base):
            raise ValueError('invalid separator')
    elif result['status']=='extended':
        x=list(map(Q,result['extension']))
        if len(x)!=n or tuple(x[:k])!=base or any(dot(r,x)<0 for r in rows) or any(dot(r,x)!=0 for r in eq):
            raise ValueError('invalid extension')
    else:raise ValueError('no exact certificate')
    return True


def separate(rows,eq,n,base):
    rows=tuple(rows);eq=tuple(eq);base=tuple(map(Q,base));k=len(base)
    if not 0<k<n:raise ValueError('bad base dimension')
    rr=rules(rows,eq);m=matrix(rr,n);count=len(rr)
    constraints=vstack((m[:,k:].T,np.ones((1,count))),format='csc')
    objective=[float(sum(c*base[j-1] for j,c in r if j<=k)) for r in rr]
    d=solve(objective,A_eq=constraints,b_eq=[0]*(n-k)+[1],bounds=(0,None))
    if d.success:
        w=[rational(x) for x in d.x]
        cut=plus(*(times(r,c) for r,c in zip(rr,w) if c))
        if all(c>=0 for c in w) and sum(w)==1 and all(j<=k for j,c in cut) and dot(cut,base)<0:
            den=lcm(*(c.denominator for j,c in cut))
            g=reduce(gcd,(abs(int(c*den)) for j,c in cut));scale=Q(den,g)
            cut=times(cut,scale)
            result={'status':'separated','cut':[[j,int(c)] for j,c in cut],
                    'certificate':[[i,str(c*scale)] for i,c in enumerate(w) if c],
                    'gap':str(dot(cut,base))}
            verify(rows,eq,n,base,result);return result
    # A numerical nonnegative dual objective is not an extendibility proof.
    p=solve(np.zeros(n),A_ub=-matrix(rows,n),b_ub=np.zeros(len(rows)),
            A_eq=matrix(eq,n) if eq else None,b_eq=np.zeros(len(eq)) if eq else None,
            bounds=[(float(x),float(x)) for x in base]+[(None,None)]*(n-k))
    if p.success:
        result={'status':'extended','extension':[str(x) for x in (*base,*(rational(x) for x in p.x[k:]))]}
        try:verify(rows,eq,n,base,result)
        except ValueError:pass
        else:return result
    return {'status':'unresolved','dual_status':int(d.status),'primal_status':int(p.status)}


def verify_implication(cut,rows,cert):
    coeff=[(i,Q(c)) for i,c in cert]
    if any(type(i) is not int or not 0<=i<len(rows) or c<0 for i,c in coeff):
        raise ValueError('invalid implication multipliers')
    if plus(*(times(rows[i],c) for i,c in coeff))!=cut:raise ValueError('invalid implication')
    return True


def implication(cut,rows,n):
    obj=np.zeros(n)
    for j,c in cut:obj[j-1]=float(c)
    d=solve(np.ones(len(rows)),A_eq=matrix(rows,n).T,b_eq=obj,bounds=(0,None))
    if not d.success:return None
    cert=[[i,str(c)] for i,x in enumerate(d.x) if (c:=rational(x))]
    try:verify_implication(cut,rows,cert)
    except ValueError:return None
    return cert
