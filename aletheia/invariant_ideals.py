"""Exact development pilot: graded invariant ideals of polynomial systems.

Only trusted bounded arithmetic ASTs are accepted. This is not a C verifier.
"""
from itertools import product
from math import prod
from time import process_time
from statistics import median
from pathlib import Path
import argparse
import ast
import json
import sympy as sp

ROOT=Path(__file__).resolve().parent.parent
DEVELOPMENT=ROOT/'benchmarks/m10s/development.json'


def parse(expr, symbols):
    def walk(t):
        if isinstance(t,ast.Constant) and type(t.value) is int:
            return sp.Integer(t.value)
        if isinstance(t,ast.Name) and t.id in symbols:
            return symbols[t.id]
        if isinstance(t,ast.UnaryOp) and isinstance(t.op,ast.USub):
            return -walk(t.operand)
        if isinstance(t,ast.BinOp):
            a,b=walk(t.left),walk(t.right)
            if isinstance(t.op,ast.Add):return a+b
            if isinstance(t.op,ast.Sub):return a-b
            if isinstance(t.op,ast.Mult):return a*b
            if isinstance(t.op,ast.Pow) and b.is_Integer and 0<=b<=12:return a**int(b)
        raise ValueError('unsupported polynomial expression')
    return walk(ast.parse(expr,mode='eval').body)


def model(row):
    names=row['vars']; ps=row['params']; d=row['degree']
    if (not names or len(names)>8 or len(ps)>3 or len(set(names+ps))!=len(names+ps)
            or type(d) is not int or not 1<=d<=6 or not row['updates']):
        raise ValueError('unsupported model')
    xs=tuple(map(sp.Symbol,names)); params=tuple(map(sp.Symbol,ps))
    init=tuple(parse(e,dict(zip(ps,params))) for e in row['initial'])
    updates=tuple(tuple(parse(e,dict(zip(names,xs))) for e in f) for f in row['updates'])
    if len(init)!=len(xs) or any(len(f)!=len(xs) for f in updates):
        raise ValueError('state dimension mismatch')
    return xs,params,init,updates,d


def exponents(n,d):
    def exact(k,left):
        if k==1:
            yield (left,);return
        for i in range(left+1):
            for tail in exact(k-1,left-i):yield (i,*tail)
    return [e for k in range(d+1) for e in exact(n,k)]


def mono(xs,e):
    return sp.prod(x**k for x,k in zip(xs,e))


def substitution(p,xs,values):
    return sp.expand(p.subs(dict(zip(xs,values)),simultaneous=True))


def samples(m,steps=12,grid=range(5)):
    xs,params,init,updates,_=m
    current={tuple(substitution(p,params,v) for p in init):(v,())
             for v in product(grid,repeat=len(params))}
    seen=dict(current)
    # Keep witnesses for actual reachable states in the unguarded model.
    for _ in range(steps):
        nxt={}
        for v,(args,path) in sorted(current.items()):
            for j,f in enumerate(updates):
                u=tuple(substitution(p,xs,v) for p in f)
                if u not in seen and u not in nxt:nxt[u]=(args,(*path,j))
        seen.update(nxt);current=nxt
        if len(seen)>5000:raise ValueError('sample cap exceeded')
        if not current:break
    return dict(sorted(seen.items()))


def replay(m,witnesses):
    """Check reachability via coefficient evaluation, not the sampling path."""
    xs,params,init,updates,_=m
    def coefficients(expr,vs):
        return sp.Poly(expr,*vs,domain=sp.QQ).terms() if vs else [((),expr)]
    initial=[coefficients(e,params) for e in init]
    transitions=[[coefficients(e,xs) for e in f] for f in updates]
    def evaluate(cs,values):
        return sum(c*prod(v**k for v,k in zip(values,e)) for e,c in cs)
    for point,(args,path) in witnesses.items():
        if (len(args)!=len(params) or len(point)!=len(xs) or
                any(not (type(v) is int or isinstance(v,sp.Rational)) for v in (*args,*point))):
            return False
        v=tuple(evaluate(cs,args) for cs in initial)
        for j in path:
            if type(j) is not int or not 0<=j<len(transitions):return False
            v=tuple(evaluate(cs,v) for cs in transitions[j])
        if v!=point:return False
    return bool(witnesses)


def matrix(points,es):
    return sp.Matrix([[sp.prod(v**k for v,k in zip(row,e)) for e in es] for row in points])


def basis(polys,xs):
    return sp.groebner(polys,*xs,order='grlex',domain=sp.QQ)


def standard(es,g):
    leads=[p.LM(order=g.order).exponents for p in g.polys]
    return [e for e in es if not any(all(a>=b for a,b in zip(e,l)) for l in leads)]


def fit_relations(points,es,xs,stats):
    m=matrix(points,es)
    stats['fits'].append([m.rows,m.cols]);stats['matrix_entries']+=m.rows*m.cols
    return [sp.expand(sum(c*mono(xs,e) for c,e in zip(v,es) if c)) for v in m.nullspace()]


def discover(m,points,method):
    xs,_,_,_,d=m
    stats={'fits':[],'matrix_entries':0,'generated_relations':0}
    g=basis([],xs)
    if method not in ('dense','incremental'):raise ValueError('unknown method')
    for k in ([d] if method=='dense' else range(1,d+1)):
        es=standard(exponents(len(xs),k),g)
        if not es:continue
        relations=fit_relations(points,es,xs,stats)
        stats['generated_relations']+=len(relations)
        if relations:g=basis([*g,*relations],xs)
    return list(g),stats


def fixed_polynomials(m):
    """Strong exact test for the restricted class p(F)=p, p(init)=0."""
    xs,params,init,updates,d=m
    es=exponents(len(xs),d);monos=[mono(xs,e) for e in es]
    blocks=[]
    for f in (init,*updates):
        isinit=f is init
        cols=[sp.Poly(substitution(p,xs,f)-(0 if isinit else p),*(params if isinit and params else xs),domain=sp.QQ).as_dict() for p in monos]
        for e in sorted(set().union(*(set(c) for c in cols))):blocks.append([c.get(e,0) for c in cols])
    mm=sp.Matrix(blocks) if blocks else sp.zeros(0,len(es))
    polys=[sp.expand(sum(c*p for c,p in zip(v,monos) if c)) for v in mm.nullspace()]
    return polys,{'matrix_entries':mm.rows*mm.cols,'shape':[mm.rows,mm.cols]}


def verify(m,points,polys):
    """Validate the proposed ideal, not the search process.

    Soundness by induction, completeness through degree D by graded division
    and a full-column-rank evaluation matrix of quotient monomials.
    """
    xs,_,init,updates,d=m
    if not replay(m,points):
        return {'sound':False,'complete':False,'reason':'sample reachability'}
    g=basis(polys,xs);gens=list(g)
    if any(substitution(p,xs,init)!=0 for p in gens):
        return {'sound':False,'complete':False,'reason':'initial condition','generators':[str(p) for p in gens]}
    relations=[]
    for i,f in enumerate(updates):
        for j,p in enumerate(gens):
            image=substitution(p,xs,f)
            quot,rem=g.reduce(image)
            if rem!=0 or sp.expand(image-sum(q*h for q,h in zip(quot,gens)))!=0:
                return {'sound':False,'complete':False,'reason':'pullback closure','generators':[str(p) for p in gens],
                        'failing_transition':i,'failing_generator':j,'remainder':str(rem)}
            relations.append({'transition':i,'generator':j,'coefficients':[str(q) for q in quot]})
    es=standard(exponents(len(xs),d),g)
    mat=matrix(points,es)
    # Separate rank path from candidate generation's nullspace.
    rank=len(mat.rref()[1])
    return {'sound':True,'complete':rank==len(es),'sample_rank':rank,
            'quotient_monomials':len(es),'bounded_invariant_dimension':len(exponents(len(xs),d))-len(es) if rank==len(es) else None,
            'certificate_matrix_entries':mat.rows*mat.cols,'generator_count':len(gens),
            'pullback_identities':relations,'generators':[str(p) for p in gens]}


def guided(m,points):
    """Stop only with a certificate at the original maximum degree."""
    xs,_,_,_,d=m
    g=basis([],xs)
    stats={'fits':[],'matrix_entries':0,'generated_relations':0,
           'certificate_attempts':[],'certificate_matrix_entries':0}
    cert=None;checkpoint=None
    for k in range(1,d+1):
        es=standard(exponents(len(xs),k),g)
        relations=fit_relations(points,es,xs,stats) if es else []
        stats['generated_relations']+=len(relations)
        if relations:g=basis([*g,*relations],xs)
        if relations or k==d:
            cert=verify(m,points,list(g))
            stats['certificate_attempts'].append({'degree':k,'sound':cert['sound'],
                'complete':cert['complete'],'reason':cert.get('reason'),
                'generators':cert.get('generators',[])})
            stats['certificate_matrix_entries']+=cert.get('certificate_matrix_entries',0)
            if cert['sound']:
                checkpoint=(list(g),cert,k)
                if cert['complete']:break
    if checkpoint is None:
        cert=verify(m,points,[]);checkpoint=([],cert,0)
        stats['certificate_attempts'].append({'degree':0,'sound':cert['sound'],
            'complete':cert['complete'],'reason':cert.get('reason'),'generators':[]})
        stats['certificate_matrix_entries']+=cert.get('certificate_matrix_entries',0)
    polys,cert,k=checkpoint
    stats['returned_degree']=k
    return polys,stats,cert


def experiment(row,repeats=3,grid=range(5)):
    m=model(row);xs=m[0];d=m[-1];out={}
    for method in ('dense','incremental','fixed','guided'):
        times=[];last=None
        for _ in range(repeats):
            start=process_time();pts=samples(m,grid=grid)
            if method=='guided':polys,stats,cert=guided(m,pts)
            else:
                if method=='fixed':polys,stats=fixed_polynomials(m)
                else:polys,stats=discover(m,pts,method)
                cert=verify(m,pts,polys)
            times.append(process_time()-start)
            last={'sample_count':len(pts),'stats':stats,'certificate':cert}
        last['median_cpu_seconds']=median(times);last['cpu_seconds']=times
        out[method]=last
    pts=samples(m,grid=grid)
    p,_=discover(m,pts,'incremental')
    if verify(m,pts,[sp.Integer(1)])['sound']:raise AssertionError('corrupt generator accepted')
    if verify(m,dict(list(pts.items())[:1]),p)['complete']:raise AssertionError('insufficient sample accepted')
    forged=dict(pts); point=next(iter(forged)); args,path=forged[point]
    forged[point]=(args,(*path,len(m[3])))
    if verify(m,forged,[])['sound']:raise AssertionError('forged sample accepted')
    a,b=(out[k]['certificate'] for k in ('dense','incremental'))
    same=a['sound'] and b['sound'] and a['complete'] and b['complete'] and a['generators']==b['generators']
    improvement=1-out['incremental']['median_cpu_seconds']/out['dense']['median_cpu_seconds']
    return {'id':row['id'],'degree':d,'monomials':len(exponents(len(xs),d)),
            'methods':out,'same_exact_ideal':same,'cpu_reduction_vs_dense':improvement,
            'grid':list(grid),
            'guided_matches_dense':out['guided']['certificate']['sound'] and out['guided']['certificate']['complete'] and a['sound'] and a['complete'] and out['guided']['certificate']['generators']==a['generators'],
            'guided_cpu_reduction_vs_dense':1-out['guided']['median_cpu_seconds']/out['dense']['median_cpu_seconds'],
            'corruption_rejected':True,'insufficient_sample_rejected':True,'forged_sample_rejected':True}


def check_queries(m,points,queries):
    polys,_,cert=guided(m,points)
    if not cert['sound']:return {'status':'abstain','verified':[]}
    xs=m[0];names={str(x):x for x in xs};g=basis(polys,xs)
    out=[]
    for expr in queries:
        p=parse(expr,names);q,r=g.reduce(p)
        valid=r==0 and sp.expand(p-sum(a*b for a,b in zip(q,g)))==0
        out.append({'polynomial':expr,'verified':valid,'coefficients':[str(a) for a in q], 'remainder':str(r)})
    return {'status':'complete' if cert['complete'] else 'partial','verified':out}


def run(path=DEVELOPMENT,repeats=3):
    data=json.loads(Path(path).read_text())
    rows=[experiment(r,repeats) for r in data['models']]
    repair=experiment(next(r for r in data['models'] if r['id']=='geo1'),repeats,range(8))
    queries=json.loads((Path(path).parent/'consequences.json').read_text())
    for row,result in zip(data['models'],rows):
        m=model(row);result['consequences']=check_queries(m,samples(m),queries[row['id']])
    row=next(r for r in data['models'] if r['id']=='geo1');m=model(row)
    repair['consequences']=check_queries(m,samples(m,grid=range(8)),queries['geo1'])
    return {'status':'development_only','models':rows,'development_repair':repair,'sympy':sp.__version__,
            'headroom_vs_dense':sum(r['same_exact_ideal'] and r['cpu_reduction_vs_dense']>=.2 for r in [*rows[:2],repair]),
            'guided_headroom_vs_dense':sum(r['guided_matches_dense'] and r['guided_cpu_reduction_vs_dense']>=.2 for r in [*rows[:2],repair]),
            'scope':'exact unguarded polynomial dynamics; no final external-family promotion claim'}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('out',type=Path);p.add_argument('--repeats',type=int,default=3);a=p.parse_args()
    if a.repeats<1:raise ValueError('repeats')
    r=run(repeats=a.repeats);a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2)+'\n')
    print(json.dumps({'status':r['status'],'headroom_vs_dense':r['headroom_vs_dense'],'guided_headroom_vs_dense':r['guided_headroom_vs_dense'],'models':[{k:v for k,v in m.items() if k!='methods'}|{'methods':{k:{'cpu':v['median_cpu_seconds'],'entries':v['stats']['matrix_entries'],'sound':v['certificate']['sound'],'complete':v['certificate']['complete'],'dimension':v['certificate'].get('bounded_invariant_dimension'),'generators':v['certificate'].get('generators'),'reason':v['certificate'].get('reason')} for k,v in m['methods'].items()}} for m in [*r['models'],r['development_repair']]]},indent=2))


if __name__=='__main__':main()
