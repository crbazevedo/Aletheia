"""Exact finite polynomial pullback closure and minimal linear behavior over QQ."""
from itertools import product
from pathlib import Path
from statistics import median
from time import process_time
import argparse
import json
import sympy as sp
from . import invariant_ideals as inv
from . import obligation_completion as oc

DEVELOPMENT = inv.ROOT / 'benchmarks/m10s3/development.json'


def add_scaled(dst, src, c):
    for i, v in src.items():
        x = dst.get(i, 0) + c*v
        if x: dst[i] = x
        else: dst.pop(i, None)


def dot(a, b):
    return sum((v*b.get(i, 0) for i, v in a.items()), sp.S.Zero)


def combine(a, rows):
    out = {}
    for i, v in a.items(): add_scaled(out, rows[i], v)
    return out


class Span:
    """Exact sparse elimination retaining the original independent vectors."""
    def __init__(self, n):
        self.n, self.rows, self.labels, self.echelon = n, [], [], {}

    def reduce(self, v):
        r = {i: sp.Rational(x) for i,x in v.items() if x}; c = {}
        if any(type(i) is not int or not 0<=i<self.n for i in r): raise ValueError('bad coordinate')
        for i,(row,coords) in sorted(self.echelon.items()):
            a = r.get(i,0)
            if a:
                add_scaled(r,row,-a); add_scaled(c,coords,a)
        return r,c

    def add(self, v, label):
        r,c=self.reduce(v)
        if not r: return False
        i=min(r); a=r[i]; coeff={k:-x/a for k,x in c.items() if x}
        coeff[len(self.rows)]=1/a
        self.echelon[i]=({k:x/a for k,x in r.items()},coeff)
        self.rows.append({k:sp.Rational(x) for k,x in v.items() if x}); self.labels.append(label)
        return True

    def coords(self,v):
        r,c=self.reduce(v)
        if r: raise ValueError('outside span')
        return c


def mat(rows,n):
    return sp.SparseMatrix(len(rows),n,{(i,j):v for i,row in enumerate(rows) for j,v in row.items() if v})


def vrow(m,i):
    return {j:m[i,j] for j in range(m.cols) if m[i,j]}


def rank(m): return len(m.rref()[1])


def weights(m):
    xs,_,_,updates,_=m
    terms=[[sp.Poly(p,*xs,domain=sp.QQ).monoms() for p in f] for f in updates]
    w=[1]*len(xs)
    for _ in range(128):
        v=[max([w[i],*(sum(a*b for a,b in zip(e,w)) for f in terms for e in f[i])]) for i in range(len(xs))]
        if max(v)>12: return None
        if v==w: return tuple(w)
        w=v
    return None


def weighted_monomials(w,bound,cap=256):
    out=[]
    def rec(i,left,prefix):
        if i==len(w):
            out.append(prefix)
            if len(out)>cap: raise ValueError('ambient cap exceeded')
            return
        for d in range(left//w[i]+1): rec(i+1,left-d*w[i],prefix+(d,))
    rec(0,bound,())
    return sorted(out,key=lambda e:(sum(a*b for a,b in zip(w,e)),sum(e),e))


def poly_vector(p,xs,index):
    d=sp.Poly(p,*xs,domain=sp.QQ).as_dict()
    if not set(d)<=index.keys(): raise ValueError('pullback outside ambient')
    return {index[e]:c for e,c in d.items() if c}


def expr(v,monos): return sp.expand(sum(c*monos[i] for i,c in v.items()))


def coefficients(expressions,params):
    ds=[oc.coeffs(e,params) for e in expressions]; keys=sorted(set().union(*(set(d) for d in ds)))
    return keys,[{i:d[k] for i,d in enumerate(ds) if d.get(k,0)} for k in keys]


def grow(seed,actions,n,column):
    space=Span(n)
    for j,v in enumerate(seed): space.add(v,(j,()))
    i=0; work=0
    while i<len(space.rows):
        v=space.rows[i]; origin,word=space.labels[i]
        for j,a in enumerate(actions):
            work+=1
            new={k:dot(r,v) for k,r in enumerate(a)} if column else combine(v,a)
            space.add(new,(origin,word+(j,)))
        i+=1
    return space,work


def construct(m,method):
    if method not in ('ambient','support','demand'): raise ValueError('unknown method')
    xs,params,init,updates,d=m; w=weights(m)
    if w is None: return {'status':'abstained','reason':'no bounded positive weight certificate'}
    try: es=weighted_monomials(w,d*max(w))
    except ValueError as e: return {'status':'abstained','reason':str(e)}
    monos=[inv.mono(xs,e) for e in es]; index={e:i for i,e in enumerate(es)}
    seeds=[index[e] for e in inv.exponents(len(xs),d)]; space=Span(len(es)); cache={}; compositions=0
    def pull(v,j):
        nonlocal compositions
        compositions+=1
        for i in v:
            if (i,j) not in cache: cache[i,j]=poly_vector(inv.substitution(monos[i],xs,updates[j]),xs,index)
        out={}
        for i,c in v.items(): add_scaled(out,cache[i,j],c)
        return out
    for i in (range(len(es)) if method=='ambient' else seeds): space.add({i:sp.S.One},('seed',i))
    i=0
    while i<len(space.rows):
        if method!='ambient':
            for j in range(len(updates)):
                v=pull(space.rows[i],j)
                if method=='support':
                    for k in sorted(v): space.add({k:sp.S.One},('support',i,j))
                else: space.add(v,('pullback',i,j))
        i+=1
    A=[[space.coords(pull(v,j)) for v in space.rows] for j in range(len(updates))]
    C=[space.coords({i:sp.S.One}) for i in seeds]; phi=[expr(v,monos) for v in space.rows]
    keys,init_cols=coefficients([inv.substitution(p,xs,init) for p in phi],params)
    reach,rwork=grow(init_cols,A,len(phi),True); r=len(reach.rows)
    Ar=[mat([reach.coords({k:dot(row,v) for k,row in enumerate(a)}) for v in reach.rows],r).T for a in A]
    Br=mat([reach.coords(v) for v in init_cols],r).T
    Cr=mat([{i:dot(c,v) for i,v in enumerate(reach.rows)} for c in C],r)
    ar_rows=[[vrow(a,i) for i in range(a.rows)] for a in Ar]
    Q,owork=grow([vrow(Cr,i) for i in range(Cr.rows)],ar_rows,r,False); q=len(Q.rows); Qm=mat(Q.rows,r)
    Amin=[mat([Q.coords(combine(v,a)) for v in Q.rows],q) for a in ar_rows]
    Cmin=mat([Q.coords(vrow(Cr,i)) for i in range(Cr.rows)],q); Bmin=Qm*Br
    z={'status':'constructed','method':method,'weights':w,'exponents':es,'seed_exponents':[es[i] for i in seeds],
       'P':mat(space.rows,len(es)),'P_labels':space.labels,'A':[mat(a,len(phi)) for a in A],'C':mat(C,len(phi)),
       'B0':mat(init_cols,len(phi)).T,'keys':keys,'R':mat(reach.rows,len(phi)).T,'R_labels':reach.labels,
       'Ar':Ar,'Br':Br,'Cr':Cr,'Q':Qm,'Q_labels':Q.labels,'Amin':Amin,'Cmin':Cmin,'Bmin':Bmin,
       'work':{'monomial_compositions':len(cache),'linear_pullbacks':compositions,'reachable_actions':rwork,'observable_actions':owork}}
    verify(m,z)
    return z


def verify(m,z):
    xs,params,init,updates,d=m
    P,A,C,B0,R,Ar,Br,Cr,Q,Amin,Cmin,Bmin=(z[k] for k in ('P','A','C','B0','R','Ar','Br','Cr','Q','Amin','Cmin','Bmin'))
    es,seeds,w=z['exponents'],z['seed_exponents'],z['weights']; monos=[inv.mono(xs,e) for e in es]
    if len(w)!=len(xs) or any(type(v) is not int or not 1<=v<=12 for v in w) or es!=weighted_monomials(w,d*max(w)) or seeds!=inv.exponents(len(xs),d): raise ValueError('bad ambient or seed grammar')
    if any(sum(a*b for a,b in zip(e,w))>w[i] for f in updates for i,p in enumerate(f) for e in sp.Poly(p,*xs,domain=sp.QQ).monoms()): raise ValueError('invalid grading')
    n,r,q,k,h=P.rows,R.cols,Q.rows,len(z['keys']),len(seeds)
    shapes=[(P,(n,len(es))),(C,(h,n)),(B0,(n,k)),(R,(n,r)),(Br,(r,k)),(Cr,(h,r)),(Q,(q,r)),(Cmin,(h,q)),(Bmin,(q,k))]
    for seq,sz in ((A,n),(Ar,r),(Amin,q)):
        if len(seq)!=len(updates): raise ValueError('missing transition')
        shapes.extend((a,(sz,sz)) for a in seq)
    if not n or not r or not q or any(a.shape!=shape or any(not v.is_Rational for v in a.todok().values()) for a,shape in shapes): raise ValueError('bad matrix shape or field')
    if rank(P)!=n or rank(R)!=r or rank(Q)!=q: raise ValueError('dependent representation')
    if len(z['R_labels'])!=r or len(z['Q_labels'])!=q: raise ValueError('missing provenance')
    phi=[expr(vrow(P,i),monos) for i in range(n)]
    def compose(p,f): return sp.expand(sum(c*inv.mono(f,e) for e,c in sp.Poly(p,*xs,domain=sp.QQ).terms()))
    for a,f in zip(A,updates):
        for i,p in enumerate(phi):
            if compose(p,f)!=expr(vrow(a,i),phi): raise ValueError('bad pullback')
    for i,e in enumerate(seeds):
        if expr(vrow(C,i),phi)!=inv.mono(xs,e): raise ValueError('bad output map')
    if z['method']=='demand':
        if len(z['P_labels'])!=n: raise ValueError('missing pullback provenance')
        for i,label in enumerate(z['P_labels']):
            if len(label)==2 and label[0]=='seed':
                j=label[1]
                if type(j) is not int or not 0<=j<len(es) or es[j] not in seeds or phi[i]!=monos[j]: raise ValueError('bad seed')
            elif len(label)==3 and label[0]=='pullback':
                j,t=label[1:]
                if type(j) is not int or not 0<=j<i or type(t) is not int or not 0<=t<len(updates) or compose(phi[j],updates[t])!=phi[i]: raise ValueError('bad pullback provenance')
            else: raise ValueError('bad pullback provenance')
    keys,cols=coefficients([compose(p,init) for p in phi],params)
    if keys!=z['keys'] or B0!=mat(cols,n).T: raise ValueError('bad initial coefficient map')
    if R*Br!=B0 or C*R!=Cr or Q*Br!=Bmin or Cmin*Q!=Cr: raise ValueError('bad reduction')
    for a,ar,amin in zip(A,Ar,Amin):
        if a*R!=R*ar or Q*ar!=amin*Q: raise ValueError('bad intertwiner')
    for i,(j,word) in enumerate(z['R_labels']):
        if type(j) is not int or not 0<=j<B0.cols or any(type(t) is not int or not 0<=t<len(A) for t in word): raise ValueError('bad reachable provenance')
        v=B0[:,j]
        for t in word: v=A[t]*v
        if v!=R[:,i]: raise ValueError('bad reachable provenance')
    for i,(j,word) in enumerate(z['Q_labels']):
        if type(j) is not int or not 0<=j<Cr.rows or any(type(t) is not int or not 0<=t<len(Ar) for t in word): raise ValueError('bad observable provenance')
        v=Cr[j,:]
        for t in word: v=v*Ar[t]
        if v!=Q[i,:]: raise ValueError('bad observable provenance')
    return True


def relations(z):
    C=z['Cmin']; vectors=C.T.nullspace()
    return sp.Matrix.hstack(*vectors).T.rref()[0] if vectors else sp.zeros(0,C.rows)


def predict(m,z):
    xs,params,init,updates,d=m; seeds=z['seed_exponents']; A,B,C,keys=z['Amin'],z['Bmin'],z['Cmin'],z['keys']
    words=[word for k in range(5) for word in product(range(len(updates)),repeat=k)]
    words.extend([(0,)*12,tuple(i%len(updates) for i in range(16))]); words=list(dict.fromkeys(words))
    for word in words:
        b=B
        for j in word: b=A[j]*b
        output=C*b; state=oc.replay_map(m,word)
        for i,e in enumerate(seeds):
            direct=sp.expand(inv.mono(state,e)); predicted=sp.expand(sum(output[i,j]*inv.mono(params,k) for j,k in enumerate(keys)))
            if direct!=predicted: raise AssertionError('future prediction mismatch')
    return {'words':len(words),'output_checks':len(words)*len(seeds)}


def summary(m,z):
    rr=relations(z); monos=[inv.mono(m[0],e) for e in z['seed_exponents']]
    return {'status':'certified','weights':z['weights'],'ambient_dimension':len(z['exponents']),
            'seed_dimension':len(monos),'lift_dimension':z['P'].rows,'reachable_dimension':z['R'].cols,'minimal_dimension':z['Q'].rows,
            'invariant_dimension':rr.rows,'invariants':[str(expr(vrow(rr,i),monos)) for i in range(rr.rows)],
            'lift_transition_nonzeros':sum(len(a.todok()) for a in z['A']),'reduced_transition_nonzeros':sum(len(a.todok()) for a in z['Amin']),'work':z['work']}


def experiment(row,repeats=3):
    m=inv.model(row); out={}; canonical=None
    for method in ('ambient','support','demand'):
        times=[]
        for _ in range(repeats):
            t=process_time(); z=construct(m,method); times.append(process_time()-t)
        if z['status']!='constructed': return {'id':row['id'],'status':'abstained','reason':z['reason']}
        rr=relations(z)
        if canonical is None: canonical=(rr,z['Q'].rows)
        elif canonical!=(rr,z['Q'].rows): raise AssertionError('different exact realizations')
        out[method]={**summary(m,z),**predict(m,z),'cpu_seconds':times,'median_cpu_seconds':median(times)}
    # Same capped symbolic path coefficient constraints as M10-S2. Equality of
    # rank with the certified exact space establishes completeness of the prefix.
    es=z['seed_exponents']; maps=list(oc.paths(m)); mm=sp.Matrix.vstack(*(oc.block(m,v,es)[1] for _,v in maps)); r=rank(mm)
    if r>len(es)-canonical[0].rows: raise AssertionError('path oracle contradiction')
    if r==len(es)-canonical[0].rows:
        vs=mm.nullspace(); old=sp.Matrix.hstack(*vs).T.rref()[0] if vs else sp.zeros(0,len(es))
        if old!=canonical[0]: raise AssertionError('prefix invariant disagreement')
    best=min(out[k]['median_cpu_seconds'] for k in ('ambient','support'))
    return {'id':row['id'],'family':row['family'],'status':'development_only','methods':out,
            'previous_path_baseline':{'paths':len(maps),'rank':r,'exact_rank':len(es)-canonical[0].rows,'complete_by_comparison':r==len(es)-canonical[0].rows},
            'demand_reduction_vs_best':1-out['demand']['median_cpu_seconds']/best}


def run(repeats=3):
    rows=[experiment(row,repeats) for row in json.loads(DEVELOPMENT.read_text())['models']]
    control=inv.model({'vars':['x'],'params':['u'],'initial':['u'],'updates':[['x**2']],'degree':1}); negative=construct(control,'demand')
    if negative['status']!='abstained': raise AssertionError('nonfinite control accepted')
    return {'status':'development_only','sympy':sp.__version__,'models':rows,'nonfinite_control':negative,'scope':'exact finite rational linear representations; no scientific promotion'}


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('out',type=Path); p.add_argument('--repeats',type=int,default=3); a=p.parse_args()
    if not 1<=a.repeats<=10: raise ValueError('repeats')
    r=run(a.repeats); a.out.parent.mkdir(parents=True,exist_ok=True); a.out.write_text(json.dumps(r,indent=2)+'\n'); print(json.dumps(r,indent=2))


if __name__=='__main__': main()
