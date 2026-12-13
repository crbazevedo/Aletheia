from fractions import Fraction as F
from collections import Counter
import json, random
import networkx as nx
import numpy as np
from scipy.optimize import linprog
import sympy as sp

def independent_sets(g):
    adj=[sum(1<<u for u in g[v]) for v in range(len(g))]
    def rec(left, S):
        if not left:
            yield S; return
        bit=left&-left; v=bit.bit_length()-1
        yield from rec(left^bit,S)
        yield from rec((left^bit)&~adj[v],S|bit)
    for mask in rec((1<<len(g))-1,0):
        if mask:
            S={i for i in range(len(g)) if mask>>i&1}
            yield S, set().union(*(set(g[v]) for v in S))

def mass(S,w): return sum(w[i] for i in S)

def atom(S,N,R,n): return [(-1 if i in S else R if i in N else 0) for i in range(n)]

def feasible(g,x,R): return all(R*x[u]+x[v]>=0 and x[u]+R*x[v]>=0 for u,v in g.edges)

def cost(S,N,R,w): return R*mass(N,w)-mass(S,w)

def cut(g,r,R,w):
    # Integer maxflow certificate for a maximum-closure instance.
    allowed=set(g)-set(g[r]); den=R.denominator; num=R.numerator
    H=(num+den)*sum(w)+1
    d=nx.DiGraph(); src='s'; sink='t'
    for v in sorted(allowed):
        d.add_edge(src,('l',v),capacity=den*w[v]+(H if v==r else 0))
        for u in g[v]: d.add_edge(('l',v),('r',u),capacity=H)
    for u in g: d.add_edge(('r',u),sink,capacity=num*w[u])
    value,flow=nx.maximum_flow(d,src,sink)
    residual=nx.DiGraph(); residual.add_nodes_from(d)
    for u,v,data in d.edges(data=True):
        f=flow[u][v]; c=data['capacity']; assert 0<=f<=c and isinstance(f,int)
        if c>f: residual.add_edge(u,v)
        if f: residual.add_edge(v,u)
    reach={src}|nx.descendants(residual,src)
    assert sink not in reach
    assert sum(data['capacity'] for u,v,data in d.edges(data=True) if u in reach and v not in reach)==value
    for v in d:
        if v not in (src,sink): assert sum(flow[u][v] for u in d.predecessors(v))==sum(flow[v].values())
    assert sum(flow[src].values())==value==sum(flow[u][sink] for u in d.predecessors(sink))
    S={v for v in allowed if ('l',v) in reach}; N=set().union(*(set(g[v]) for v in S))
    assert r in S and S.isdisjoint(N)
    result=F(value-den*mass(allowed,w),den)
    assert result==cost(S,N,R,w)
    return result,S

def lp(g,r,R,w):
    rows=[]; n=len(g)
    for u,v in g.edges:
        a=np.zeros(n); a[u]=-float(R); a[v]=-1; rows.append(a)
        a=np.zeros(n); a[u]=-1; a[v]=-float(R); rows.append(a)
    obj=np.zeros(n);obj[r]=1
    res=linprog(obj,A_ub=rows,b_ub=np.zeros(len(rows)),A_eq=[w],b_eq=[1],bounds=[(None,None)]*n,method='highs')
    return res

def extreme_test(g,sets,c):
    n=len(g);R=F(2)
    rows=[]
    for u,v in g.edges:
        a=[0]*n;a[u]=2;a[v]=1;rows.append(a)
        a=[0]*n;a[u]=1;a[v]=2;rows.append(a)
    def check(x,pred):
        active=[a for a in rows if sum(u*v for u,v in zip(a,x))==0]
        rank=sp.Matrix(active).rank() if active else 0
        assert (rank==n-1)==pred
        c['ray_checks']+=1
    for S,N in sets:
        b=nx.Graph();b.add_nodes_from(S|N); b.add_edges_from((u,v) for u in S for v in g[u])
        W=set(g)-S-N
        pred=nx.is_connected(b) and all(g.subgraph(W).degree(v)>0 for v in W)
        check(atom(S,N,R,n),pred)
    for v in g:
        W=set(g)-{v};check([int(u==v) for u in g],all(g.subgraph(W).degree(u)>0 for u in W))

def decomposition(g,sets,R,rng,c):
    n=len(g); x=[F(rng.randrange(4)) for _ in g]
    for S,N in rng.choices(sets,k=5):
        q=rng.randrange(1,6); x=[a+q*b for a,b in zip(x,atom(S,N,R,n))]
    assert feasible(g,x,R)
    levels=sorted({-v for v in x if v<0}); y=[F(0)]*n; prev=F(0)
    for t in levels:
        S={i for i in g if -x[i]>=t};N=set().union(*(set(g[v]) for v in S))
        assert S.isdisjoint(N)
        y=[a+(t-prev)*b for a,b in zip(y,atom(S,N,R,n))];prev=t
    z=[a-b for a,b in zip(x,y)]
    assert min(z)>=0 and all(z[i]==0 for i in g if x[i]<0)
    c['decompositions']+=1

def analyze(g,sets,R,w,roots,c):
    scores=[(cost(S,N,R,w),S,N) for S,N in sets]
    low,Sbad,Nbad=min(scores,key=lambda z:z[0])
    if low<=0:
        # A zero-mass direction with a negative root proves unboundedness.
        r=min(Sbad);j=next(i for i in g if i not in Sbad)
        d=atom(Sbad,Nbad,R,len(g));d[j]-=low/F(w[j]);assert feasible(g,d,R)
        assert sum(a*b for a,b in zip(w,d))==0 and d[r]==-1
        base=[F(int(i==j),w[j]) for i in g];assert feasible(g,base,R)
        out=lp(g,r,R,w);assert out.status==3, (g.edges,R,w,out.message)
        c['unbounded_controls']+=1;return None
    result={}
    for r in roots:
        exact,S,N=min((q for q in scores if r in q[1]),key=lambda z:z[0])
        cutval,T=cut(g,r,R,w);assert cutval==exact
        x=[v/exact for v in atom(S,N,R,len(g))];assert feasible(g,x,R) and sum(a*b for a,b in zip(w,x))==1
        res=lp(g,r,R,w);assert res.success and abs(res.fun+float(1/exact))<1e-7,(res.message,res.fun,exact)
        c['bounded_rooted_cases']+=1
        c['edge_inequalities_checked']+=2*len(g.edges)
        result[str(r)]={'cost':str(exact),'negative':str(1/exact),'S':sorted(T),'neighbors':sorted(set().union(*(set(g[v]) for v in T)))}
    return result

def run():
    c=Counter(); rng=random.Random(20261213)
    atlas=[nx.convert_node_labels_to_integers(g) for g in nx.graph_atlas_g() if 2<=len(g)<=6 and nx.is_connected(g)]
    named={'C5':nx.cycle_graph(5),'C6':nx.cycle_graph(6),'C8':nx.cycle_graph(8),'Petersen':nx.petersen_graph(),'prism':nx.circular_ladder_graph(3),'K3,3':nx.complete_bipartite_graph(3,3),'cube':nx.cubical_graph(),'Heawood':nx.heawood_graph(),'ladder8':nx.circular_ladder_graph(8),'Mobius-Kantor':nx.moebius_kantor_graph(),'Pappus':nx.pappus_graph()}
    for g in atlas:
        sets=list(independent_sets(g));c['atlas_graphs']+=1;c['independent_sets_atlas']+=len(sets)
        for R in (F(5,4),F(2),F(4)):
            analyze(g,sets,R,[1]*len(g),list(g),c);decomposition(g,sets,R,rng,c)
        if len(g)<=5:
            extreme_test(g,sets,c)
            for R in (F(2),F(4)):
                analyze(g,sets,R,[(v%3)+1 for v in g],list(g),c);decomposition(g,sets,R,rng,c)
    report={};phases={}
    for name,g in named.items():
        g=nx.convert_node_labels_to_integers(g);sets=list(independent_sets(g));c['named_graphs']+=1;c['independent_sets_named']+=len(sets)
        report[name]={str(R):analyze(g,sets,R,[1]*len(g),[0] if len(g)>10 else list(g),c) for R in (F(5,4),F(3,2),F(7,4),F(2),F(4))}
        # Exact lower envelope: all candidate line intersections and midpoints.
        lines={(len(N),len(S)) for S,N in sets if 0 in S};cuts={F(1)}
        for a,b in lines:
            for d,e in lines:
                if a!=d and F(b-e,a-d)>1: cuts.add(F(b-e,a-d))
        cuts=sorted(cuts);intervals=[]
        for l,h in zip(cuts,cuts[1:]+[cuts[-1]+1]):
            t=(l+h)/2; a,b=min(lines,key=lambda ab: t*ab[0]-ab[1]);
            if not intervals or intervals[-1]['line']!=[a,b]:intervals.append({'R_from':str(l),'line':[a,b]})
        phases[name]=intervals
    return {'counts':dict(c),'named':report,'phases':phases,'seed':20261213,'versions':{'networkx':nx.__version__,'sympy':sp.__version__}}
if __name__=='__main__': print(json.dumps(run(),indent=2))
