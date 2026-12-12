"""M09: exact discovery of generating coordinates from polynomial observables.

This engine has no target theorem access during induction. It uses exact QQ
linear algebra, with a nonzero Jacobian minor as an independence certificate.
"""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import comb
import json
import sympy as sp


def poly(e, xs):
    return sp.Poly(e, *xs, domain=sp.QQ)


def corpus(name):
    if name == 'geometry':
        x,y,u,v=sp.symbols('x y u v')
        xs=(x,y,u,v)
        fs=((x+u)**2+(y+v)**2,x*x+y*y,(x-u)**2+(y-v)**2,
            u*u+v*v,x*u+y*v,(x*v-y*u)**2,
            (2*x+u)**2+(2*y+v)**2,(x+2*u)**2+(y+2*v)**2)
        expert=(1,3,4)
    elif name == 'symmetric':
        x,y,z=sp.symbols('x y z')
        xs=(x,y,z)
        fs=(x+y+z,x*y+x*z+y*z,x*y*z,x*x+y*y+z*z,
            x**3+y**3+z**3,x*x*y*y+x*x*z*z+y*y*z*z,
            (x*y*z)**2,(x+y)*(y+z)*(z+x))
        expert=(0,1,2)
    else:
        raise ValueError('unknown corpus')
    return tuple(poly(f,xs) for f in fs),expert


def witness_tables(obs):
    xs=obs[0].gens
    # Fixed rational sample locations, used only as positive independence witnesses.
    points=[tuple(range(1,len(xs)+1)),tuple(range(0,len(xs))),
            tuple((-1)**i*(i+1) for i in range(len(xs))),
            tuple(i*i+1 for i in range(len(xs)))]
    jac=[[p.as_expr().diff(x) for x in xs] for p in obs]
    return [(pt,sp.Matrix([[f.subs(dict(zip(xs,pt))) for f in row] for row in jac]))
            for pt in points]


def witness(basis,tables):
    for pt,j in tables:
        for cols in combinations(range(j.cols),len(basis)):
            minor=j.extract(basis,cols).det()
            if minor!=0:
                return {'point':pt,'primitive_columns':cols,'determinant':str(minor)}
    return None


def exponents(k,degree):
    return sorted((e for e in product(range(degree+1),repeat=k) if sum(e)<=degree),
                  key=lambda e:(sum(e),e))


def fit(obs,basis,degree,cert,stats):
    """Fit polynomial definitions from source only; exact augmented RREF."""
    if cert is None:
        stats['no_independence_witness']+=1
        return None
    xs=obs[0].gens
    ys=sp.symbols('t0:'+str(len(basis)))
    es=exponents(len(basis),degree)
    powers=[[obs[i]**d for d in range(degree+1)] for i in basis]
    cols=[]
    for e in es:
        p=poly(1,xs)
        for i,d in enumerate(e):
            if d:
                p*=powers[i][d]
        cols.append(p.as_dict())
    targets=[p.as_dict() for p in obs]
    rows=sorted(set().union(*(set(d) for d in cols+targets)))
    mat=sp.Matrix([[d.get(m,0) for d in cols+targets] for m in rows])
    stats['linear_systems']+=1
    stats['matrix_entries']+=mat.rows*mat.cols
    stats['feature_columns']+=len(cols)
    reduced,pivots=mat.rref()
    if tuple(pivots)!=tuple(range(len(cols))):
        return None
    defs=tuple(sp.Poly.from_dict({e:reduced[i,len(cols)+j]
                                for i,e in enumerate(es) if reduced[i,len(cols)+j]},
                                ys,domain=sp.QQ) for j in range(len(obs)))
    cost=sum(len(p.terms()) if not p.is_zero else 0 for p in defs)
    cost+=sum(len(obs[i].terms()) for i in basis)
    return {'basis':tuple(basis),'definitions':defs,'certificate':cert,'dictionary_slots':cost}


def fresh_stats():
    return dict(subsets=0,no_independence_witness=0,linear_systems=0,matrix_entries=0,feature_columns=0)


def discover(obs,degree=3):
    tables=witness_tables(obs);stats=fresh_stats()
    for k in range(1,4):
        found=[]
        for basis in combinations(range(len(obs)),k):
            stats['subsets']+=1
            f=fit(obs,basis,degree,witness(basis,tables),stats)
            if f is not None:
                found.append(f)
        if found:
            return min(found,key=lambda d:(d['dictionary_slots'],d['basis'])),stats
    return None,stats


def verify_dictionary(obs,learned):
    """Independent reconstruction path: expression substitution then expansion."""
    basis=learned['basis']; defs=learned['definitions']
    if not basis or len(defs)!=len(obs) or len(set(basis))!=len(basis) or any(type(i) is not int or i<0 or i>=len(obs) for i in basis):
        raise ValueError('bad dictionary')
    cert=witness(basis,witness_tables(obs))
    if cert is None or cert!=learned['certificate']:
        raise ValueError('bad independence certificate')
    expected=sp.symbols('t0:'+str(len(basis)))
    if any(not isinstance(d,sp.Poly) or d.gens!=expected or d.domain!=sp.QQ for d in defs):
        raise ValueError('definition must be a rational polynomial in the formal coordinates')
    env=dict(zip(defs[0].gens,[obs[i].as_expr() for i in basis]))
    if any(poly(sp.expand(d.as_expr().subs(env,simultaneous=True)),obs[0].gens)!=p for d,p in zip(defs,obs)):
        raise ValueError('invalid reconstruction')
    return True


def evaluate(query,obs):
    if query[0]=='monomial':
        p=poly(1,obs[0].gens)
        for i in query[1]:
            p*=obs[i]
        return p
    _,form,power=query
    p=poly(0,obs[0].gens)
    for i,c in form:
        p+=obs[i]*c
    return p**power


def key(p):
    return tuple(p.terms())


def queries(n):
    """Fixed grammar, formal deduplication; called after the dictionaries freeze."""
    symbols=sp.symbols('o0:'+str(n))
    formal=tuple(poly(x,symbols) for x in symbols)
    raw=[]
    for k in (2,3,4):
        raw.extend(('monomial',idx) for idx in combinations_with_replacement(range(n),k))
    forms=[((i,1),) for i in range(n)]
    for i,j in combinations(range(n),2):
        forms.extend(((i,a),(j,b)) for a,b in ((1,1),(1,-1),(1,2),(2,1),(2,2)))
    raw.extend(('power',f,k) for f in forms for k in (2,3,4))
    seen=set(); out=[]
    for q in raw:
        p=evaluate(q,formal); k=key(p)
        if k not in seen:
            seen.add(k);out.append((q,int(p.total_degree()),str(p.as_expr())))
    return out


def normalize_corpus(qs,obs):
    groups=defaultdict(list);slots=0;peak=0
    for i,(q,_,_) in enumerate(qs):
        p=evaluate(q,obs)
        n=0 if p.is_zero else len(p.terms())
        slots+=n;peak=max(peak,n)
        groups[key(p)].append(i)
    partition=sorted(tuple(g) for g in groups.values())
    equal=sum(comb(len(g),2) for g in partition)
    high=sum(comb(len(g),2)-comb(sum(qs[i][1]<4 for i in g),2) for g in partition)
    examples=[]
    for g in partition:
        if len(g)>1 and any(qs[i][1]==4 for i in g):
            a=next(i for i in g if qs[i][1]==4)
            b=next(i for i in g if i!=a)
            examples.append([qs[a][2],qs[b][2]])
    return partition,{'slots':slots,'peak_terms':peak,'equality_pairs':equal,
                      'high_order_pairs':high,'distinct_normal_forms':len(partition),
                      'examples':examples[:8]}


def public(d):
    return {'basis':d['basis'],'dictionary_slots':d['dictionary_slots'],
            'certificate':d['certificate'],'definitions':[str(p.as_expr()) for p in d['definitions']]}


def experiment(name):
    obs,expert_basis=corpus(name)
    learned,search=discover(obs)
    linear,linear_stats=discover(obs,degree=1)
    expert_stats=fresh_stats();expert_stats['subsets']=1
    expert=fit(obs,expert_basis,3,witness(expert_basis,witness_tables(obs)),expert_stats)
    if expert is None:
        raise AssertionError('expert comparator invalid')
    if learned is None:
        return {'domain':name,'gate':False,'reason':'no complete independent coordinate dictionary',
                'search':search,'linear_search':linear_stats}
    verify_dictionary(obs,learned);verify_dictionary(obs,expert)
    # Freeze both dictionaries before the first evaluation expression is generated.
    qs=queries(len(obs))
    truth,direct=normalize_corpus(qs,obs)
    pred,lr=normalize_corpus(qs,learned['definitions'])
    ex,er=normalize_corpus(qs,expert['definitions'])
    # All pairs, not a sample: partitions uniquely encode equality vs inequality.
    same=truth==pred
    expert_same=truth==ex
    if not expert_same:
        raise AssertionError('expert representation disagreement')
    for r,d in ((lr,learned),(er,expert)):
        r['dictionary_slots']=d['dictionary_slots']
        r['total_slots']=r['slots']+r['dictionary_slots']
    direct['total_slots']=direct['slots']
    reduction=1-lr['total_slots']/direct['total_slots']
    gate=same and reduction>=0.2 and lr['high_order_pairs']>0
    return {'domain':name,'observables':[str(p.as_expr()) for p in obs],
            'query_count':len(qs),'all_pairs':comb(len(qs),2),
            'partition_equal':same,'expert_partition_equal':expert_same,
            'learned':public(learned),'expert':public(expert),
            'linear_only_complete':linear is not None,'search':search,
            'linear_search':linear_stats,'expert_search':expert_stats,
            'direct_metrics':direct,'learned_metrics':lr,'expert_metrics':er,
            'net_reduction':reduction,'gate':gate}


def run():
    reports=[experiment(name) for name in ('geometry','symmetric')]
    return {'status':'finite_exact_symbolic_evaluation',
            'sympy_version':sp.__version__,'domains':reports,
            'promotion_gate':all(r['gate'] for r in reports),
            'scope':'explicit polynomial observables, coordinate subsets, exact QQ; no novel theorem, Lean or total compute advantage claim'}


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
