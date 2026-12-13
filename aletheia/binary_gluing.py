"""Exact binary gluing via signed graph balance."""
from itertools import combinations, product

def verify(edges, witness):
    return bool(witness) and all(
        b == witness[(i+1)%len(witness)][0] and
        (min(a,b),max(a,b),c) in edges
        for i,(a,b,c) in enumerate(witness)
    ) and sum(c for a,b,c in witness)%2 == 1

def solve(n, edges):
    values = {}
    paths = {}
    for root in range(n):
        if root in values: continue
        values[root]=0
        paths[root]=[]
        queue=[root]
        for u in queue:
            for a,b,c in edges:
                if u not in (a,b): continue
                v=b if u==a else a
                if v not in values:
                    values[v]=values[u]^c
                    paths[v]=paths[u]+[(u,v,c)]
                    queue.append(v)
                elif values[u]^values[v]!=c:
                    return None, paths[u]+[(u,v,c)]+[(j,i,d) for i,j,d in reversed(paths[v])]
    return values,None

def run():
    counts=[0,0]
    for labels in product(range(3),repeat=6):
        edges=[(a,b,t-1) for (a,b),t in zip(combinations(range(4),2),labels) if t]
        truth=any(all(x[a]^x[b]==c for a,b,c in edges) for x in product(range(2),repeat=4))
        values,witness=solve(4,edges)
        assert truth==(values is not None)
        if truth:
            assert all(values[a]^values[b]==c for a,b,c in edges)
        else:
            assert verify(edges,witness)
            bad=witness.copy()
            a,b,c=bad[0]
            bad[0]=(a,b,1-c)
            assert not verify(edges,bad)
        counts[int(truth)]+=1
    return {"infeasible":counts[0],"feasible":counts[1],"total":sum(counts)}

if __name__=="__main__":
    print(run())
