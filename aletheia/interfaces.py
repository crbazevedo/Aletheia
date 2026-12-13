"""Finite group codes: exact optimal vertex interfaces on leaf trees."""
from collections import deque
from itertools import combinations, permutations, product
from math import prod
from random import Random
import json


def cyclic(q):
    return tuple(tuple((a+b)%q for b in range(q)) for a in range(q))


def symmetric3():
    ps=list(permutations(range(3)))
    return tuple(tuple(ps.index(tuple(a[i] for i in b)) for b in ps) for a in ps)


def validate_group(g):
    q=len(g); labels=set(range(q))
    if (q<2 or any(len(row)!=q or any(type(x) is not int for x in row) or set(row)!=labels for row in g)
            or tuple(g[0])!=tuple(range(q)) or any(row[0]!=i for i,row in enumerate(g))
            or any({g[a][b] for a in range(q)}!=labels for b in range(q))
            or any(g[g[a][b]][c]!=g[a][g[b][c]] for a,b,c in product(range(q),repeat=3))):
        raise ValueError('invalid group table (identity must be 0)')


def mul(g,a,b):
    return tuple(g[x][y] for x,y in zip(a,b))


def closure(g,n,gens):
    gens=tuple(gens); zero=(0,)*n; seen={zero}; queue=[zero]
    for x in queue:
        for a in gens:
            y=mul(g,x,a)
            if y not in seen:seen.add(y);queue.append(y)
    return frozenset(seen)


def validate_code(g,n,code):
    q=len(g); c=frozenset(code)
    if not c or (0,)*n not in c or any(len(x)!=n or any(type(a) is not int or not 0<=a<q for a in x) for x in c):
        raise ValueError('invalid codeword')
    gens=[]; got=frozenset({(0,)*n})
    for x in sorted(c):
        if x not in got:
            gens.append(x);got=closure(g,n,gens)
            if not got<=c:raise ValueError('not a subgroup')
    if got!=c:raise ValueError('not a subgroup')
    return c


def tree(n,kind):
    if n<3:raise ValueError('at least three leaves')
    if kind=='star':return tuple((i,n) for i in range(n))
    if kind!='cubic':raise ValueError('unknown topology')
    if n==3:return tree(n,'star')
    last=2*n-3
    return tuple(sorted([(0,n),(1,n),(n-2,last),(n-1,last)]+
                        [(i,n+i-1) for i in range(2,n-2)]+[(v,v+1) for v in range(n,last)]))


def adjacency(n,edges):
    edges=tuple(edges);N=len(edges)+1;adj=[[] for _ in range(N)]
    if n<3 or N<=n or len(set(edges))!=len(edges):raise ValueError('invalid tree')
    for a,b in edges:
        if type(a) is not int or type(b) is not int or not 0<=a<b<N:raise ValueError('invalid edge')
        adj[a].append(b);adj[b].append(a)
    if any(len(adj[i])!=1 for i in range(n)) or any(len(adj[i])<2 for i in range(n,N)):
        raise ValueError('leaf/hidden incidence mismatch')
    seen={0};queue=[0]
    for u in queue:
        for v in adj[u]:
            if v not in seen:seen.add(v);queue.append(v)
    if len(seen)!=N:raise ValueError('not a tree')
    return adj


def branches(adj,n,v):
    out=[]
    for u in sorted(adj[v]):
        seen={v,u};queue=[u]
        for a in queue:
            for b in adj[a]:
                if b not in seen:seen.add(b);queue.append(b)
        out.append(tuple(sorted(a for a in queue if a<n)))
    return tuple(out)


def supported(x,S):return tuple(a if i in S else 0 for i,a in enumerate(x))


def construct(g,n,code,edges):
    validate_group(g);c=validate_code(g,n,code);edges=tuple(edges);adj=adjacency(n,edges)
    state=[{x:x[i] for x in c} for i in range(n)];blocks={};sizes=[len(g)]*n
    for v in range(n,len(adj)):
        parts=branches(adj,n,v)
        local=[frozenset(x for x in c if supported(x,S)==x) for S in parts]
        H=frozenset(x for x in c if all(supported(x,S) in c for S in parts))
        if len(H)!=prod(map(len,local)):raise AssertionError('disjoint support product mismatch')
        rest=set(c);classes=[];lookup={}
        while rest:
            a=min(rest);coset=frozenset(mul(g,a,b) for b in H)
            if not coset<=rest:raise AssertionError('not a partition')
            for x in coset:lookup[x]=len(classes)
            rest-=coset;classes.append(coset)
        state.append(lookup);blocks[v]=tuple(classes);sizes.append(len(classes))
    relations={e:frozenset((state[e[0]][x],state[e[1]][x]) for x in c) for e in edges}
    return {'sizes':tuple(sizes),'relations':relations,'blocks':blocks}


def verify_rectangles(n,c,edges,blocks):
    """Check upper cover and a matching lower bound, without group multiplication."""
    adj=adjacency(n,edges);checks=0
    if set(blocks)!=set(range(n,len(adj))):raise ValueError('missing hidden vertex')
    for v,classes in blocks.items():
        parts=branches(adj,n,v);seen=set();reps=[]
        for block in classes:
            if not block or not block<=c or seen&block:raise ValueError('invalid rectangle partition')
            seen.update(block);reps.append(min(block))
            projections=[{tuple(x[i] for i in S) for x in block} for S in parts]
            if prod(map(len,projections))!=len(block):raise ValueError('not a rectangle')
        if seen!=c:raise ValueError('incomplete rectangle cover')
        for a,b in combinations(reps,2):
            if not any(tuple(b[i] if i in S else a[i] for i in range(n)) not in c for S in parts):
                raise ValueError('representatives do not establish lower bound')
            checks+=1
    return checks


def evaluator(n,edges,network):
    """Tree messages from raw binary tables; no quotient or group operations."""
    adj=adjacency(n,edges);sizes=network['sizes'];relations=network['relations']
    if len(sizes)!=len(adj) or set(relations)!=set(edges) or any(type(s) is not int or s<1 for s in sizes):
        raise ValueError('invalid network')
    root=n;parent={root:None};order=[root]
    for u in order:
        for v in adj[u]:
            if v not in parent:parent[v]=u;order.append(v)
    masks={}
    for v in order[1:]:
        u=parent[v];e=(min(u,v),max(u,v));arr=[0]*sizes[v]
        for a,b in relations[e]:
            if not 0<=a<sizes[e[0]] or not 0<=b<sizes[e[1]]:raise ValueError('invalid edge row')
            i,j=(a,b) if v==e[0] else (b,a)
            arr[i]|=1<<j
        masks[v]=arr
    def accepts(x):
        if len(x)!=n or any(type(a) is not int or not 0<=a<sizes[i] for i,a in enumerate(x)):
            raise ValueError('invalid boundary tuple')
        avail=[1<<x[i] if i<n else (1<<s)-1 for i,s in enumerate(sizes)]
        for v in reversed(order[1:]):
            bits=avail[v];message=0
            while bits:
                b=bits&-bits;bits-=b;message|=masks[v][b.bit_length()-1]
            avail[parent[v]]&=message
        return bool(avail[root])
    return accepts


def flat_width(c,q,n):
    projections={S:{tuple(x[i] for i in S) for x in c}
                 for k in range(1,n+1) for S in combinations(range(n),k)}
    missing=set(product(range(q),repeat=n))-c
    for k in range(1,n+1):
        scopes=[S for S in projections if len(S)==k]
        if all(any(tuple(x[i] for i in S) not in projections[S] for S in scopes) for x in missing):return k
    raise AssertionError('full projection must suffice')


def evaluate(g,n,c,kind):
    edges=tree(n,kind);net=construct(g,n,c,edges);accept=evaluator(n,edges,net)
    count=len(g)**n
    for x in product(range(len(g)),repeat=n):
        if accept(x)!=(x in c):raise AssertionError('boundary mismatch')
    checks=verify_rectangles(n,c,edges,net['blocks'])
    for v,classes in net['blocks'].items():
        if len(classes)!=net['sizes'][v]:raise AssertionError('wrong domain size')
    return {'topology':kind,'codewords':len(c),'domains':list(net['sizes'][n:]),
            'boundary_checks':count,'lower_bound_pairs':checks,
            'edge_rows':sum(map(len,net['relations'].values())),
            'full_codeword_domain':len(c)}


def all_binary_codes():
    g=cyclic(2);universe=list(product(range(2),repeat=4));zero=frozenset({(0,)*4})
    seen={zero};queue=[zero]
    for c in queue:
        for a in universe:
            if a in c:continue
            d=frozenset(c|{mul(g,x,a) for x in c})
            if d not in seen:seen.add(d);queue.append(d)
    return sorted(seen,key=lambda c:(len(c),sorted(c)))


def run():
    conservation=[]
    for q in (2,3,4):
        g=cyclic(q)
        for n in range(3,7):
            c=frozenset((*x,(-sum(x))%q) for x in product(range(q),repeat=n-1))
            width=flat_width(c,q,n)
            assert width==n
            assert all(len({tuple(x[j] for j in S) for x in c})==q**len(S) for k in range(1,n) for S in combinations(range(n),k))
            for kind in ('star','cubic'):
                r=evaluate(g,n,c,kind)
                assert r['domains']==([q**(n-1)] if kind=='star' else [q*q]*(n-2))
                conservation.append({'q':q,'n':n,'flat_width':width,**r})
    rng=Random(823);groups=[]
    for name,g in [('Z2',cyclic(2)),('Z3',cyclic(3)),('Z4',cyclic(4)),('S3',symmetric3())]:
        q=len(g);noncommutative=any(g[a][b]!=g[b][a] for a,b in product(range(q),repeat=2))
        if name=='Z2':codes=all_binary_codes();assert len(codes)==67
        else:
            candidates=[closure(g,4,[tuple(rng.randrange(q) for _ in range(4)) for _ in range(rng.randint(1,3))]) for _ in range(24)]
            candidates.extend([frozenset((a,)*4 for a in range(q)),frozenset((a,b,a,b) for a,b in product(range(q),repeat=2))])
            codes=sorted(set(candidates),key=lambda c:(len(c),sorted(c)))
        rows=[];nonabelian_codes=0
        for c in codes:
            if noncommutative:
                nonabelian_codes+=any(mul(g,a,b)!=mul(g,b,a) for a,b in combinations(sorted(c),2))
            width=flat_width(c,q,4)
            for kind in ('star','cubic'):
                rows.append({'flat_width':width,**evaluate(g,4,c,kind)})
        groups.append({'group':name,'codes':len(codes),'nonabelian_codes':nonabelian_codes,'realizations':rows})
    g=cyclic(2);n=3;c=frozenset((a,b,a^b) for a,b in product(range(2),repeat=2));edges=tree(n,'star');net=construct(g,n,c,edges)
    corrupted=dict(net,relations=dict(net['relations']));corrupted['relations'][edges[0]]=frozenset()
    assert not evaluator(n,edges,corrupted)((0,0,0))
    corrupted['relations']={e:frozenset(product(range(net['sizes'][e[0]]),range(net['sizes'][e[1]]))) for e in edges}
    assert evaluator(n,edges,corrupted)((1,0,0)) and (1,0,0) not in c
    for fn in (lambda:construct(g,n,c|{(1,0,0)},edges),lambda:construct(g,n,c,edges+((0,1),)),
               lambda:verify_rectangles(n,c,edges,{n:net['blocks'][n][:-1]})):
        try:fn()
        except ValueError:pass
        else:raise AssertionError('corruption accepted')
    return {'status':'development','conservation':conservation,'groups':groups,'controls':'passed'}


if __name__=='__main__':print(json.dumps(run(),indent=2))
