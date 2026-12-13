"""M11-G: exact fractional grouping and interaction-order controls.
Run: python m11g_interaction_order.py > m11g_results.json
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from functools import lru_cache
import random, json
import numpy as np
import scipy
from scipy.optimize import linprog

SEED=20261213


def regret(x,d,h,b):
    return h*max(x-d,0)+b*max(d-x,0)


def value(d,h,b,w):
    return min((sum(w[i]*regret(x,d[i],h[i],b[i]) for i in range(len(d))),x) for x in sorted(set(d)))


def newsvendor(d,h,b,w):
    n=len(d);opt,x=value(d,h,b,w)
    lo=[w[i]*(h[i] if x>d[i] else -b[i]) for i in range(n)]
    hi=[w[i]*(-b[i] if x<d[i] else h[i]) for i in range(n)]
    assert sum(lo)<=0<=sum(hi)
    g=lo[:];need=-sum(g)
    for i in range(n):
        z=min(need,hi[i]-lo[i]);g[i]+=z;need-=z
    assert need==0 and sum(g)==0 and all(a<=v<=b0 for a,v,b0 in zip(lo,g,hi))
    groups=[];res=g[:]
    plus=[i for i,v in enumerate(g) if v>0];minus=[i for i,v in enumerate(g) if v<0]
    i=j=0
    while i<len(plus) and j<len(minus):
        u,v=plus[i],minus[j];z=min(res[u],-res[v]);assert z>0
        p=[F(0)]*n;p[u]=w[u]*z/g[u];p[v]=w[v]*z/(-g[v]);groups.append(p)
        res[u]-=z;res[v]+=z
        if res[u]==0:i+=1
        if res[v]==0:j+=1
    assert all(v==0 for v in res)
    for i,v in enumerate(g):
        if v==0:
            p=[F(0)]*n;p[i]=w[i];groups.append(p)
    def verify(gs):
        return (all(len(p)==n and min(p)>=0 and sum(a>0 for a in p)<=2 for p in gs)
                and all(sum(p[i] for p in gs)==w[i] for i in range(n))
                and all(value(d,h,b,p)[0]==sum(p[i]*regret(x,d[i],h[i],b[i]) for i in range(n)) for p in gs)
                and sum(value(d,h,b,p)[0] for p in gs)==opt)
    assert verify(groups)
    broken=[p[:] for p in groups];broken[0][0]+=F(1,1000);assert not verify(broken)
    pair={}
    for i,j in combinations(range(n),2):
        p=[F(0)]*n;p[i]=w[i];p[j]=w[j];pair[i,j]=value(d,h,b,p)[0]
    @lru_cache(None)
    def best(mask):
        if not mask:return F(0)
        i=(mask&-mask).bit_length()-1;rest=mask^(1<<i)
        return max([best(rest)]+[pair[i,j]+best(rest^(1<<j)) for j in range(i+1,n) if rest>>j&1])
    dis=best((1<<n)-1);assert 0<=dis<=opt
    return {'demands':d,'holding':h,'shortage':b,'weights':list(map(str,w)),
            'optimal_action':x,'global':str(opt),'fractional_pairs':str(sum(value(d,h,b,p)[0] for p in groups)),
            'disjoint_pairs':str(dis),'gap':str(opt-dis),'groups':len(groups),'weight_checks':n,
            'breakpoint_checks':len(groups)*len(set(d)),
            'pieces':[{'weights':{str(i):str(z) for i,z in enumerate(p) if z},'value':str(value(d,h,b,p)[0])} for p in groups]}


def inventory_controls():
    rng=random.Random(SEED);cases=[]
    for _ in range(64):
        n=rng.randint(3,8);d=[rng.randint(0,12) for _ in range(n)]
        h=[rng.randint(1,5) for _ in d];b=[rng.randint(1,5) for _ in d]
        w=[rng.randint(1,9) for _ in d];s=sum(w)
        cases.append(newsvendor(d,h,b,[F(v,s) for v in w]))
    cases.extend([newsvendor([0,1,1],[2,1,1],[1,1,1],[F(1,3)]*3),
                  newsvendor([4,4,4],[1,5,2],[5,1,3],[F(1,3)]*3),
                  newsvendor([0,0,12,12],[1,2,3,4],[4,3,2,1],[F(1,4)]*4),
                  newsvendor([0,3,3,10],[2,5,1,4],[3,1,4,2],[F(1,4)]*4)])
    assert cases[64]['global']=='2/3' and cases[64]['disjoint_pairs']=='1/3'
    return cases


def masks(n):return list(combinations(range(n),2))

@lru_cache(None)
def partitions(n):
    # Restricted growth strings enumerate unlabeled set partitions exactly.
    def rec(a):
        if len(a)==n:
            yield tuple(a);return
        for z in range(max(a)+2):yield from rec(a+[z])
    out=[];edges=masks(n)
    for a in rec([0]):
        cm=sum(1<<i for i,(u,v) in enumerate(edges) if a[u]!=a[v])
        out.append((max(a)+1,cm,a))
    return sorted(out)

@lru_cache(None)
def balanced_labelings(ell,r):
    lo,extra=divmod(ell,r)
    # Enumerate labeled balanced partitions, including unused labels when ell<r.
    assignments=[a for a in product(range(r),repeat=ell)
                 if sorted(a.count(j) for j in range(r))==[lo]*(r-extra)+[lo+1]*extra]
    assert assignments
    counts=[sum(a[i]==a[j] for a in assignments) for i,j in combinations(range(ell),2)]
    b=F(sum(comb(lo+int(i<extra),2) for i in range(r)),comb(ell,2))
    assert all(F(c,len(assignments))==b for c in counts)
    return b,len(assignments),len(counts)

@lru_cache(None)
def local_min(ell,r):
    es=masks(ell)
    return min(sum(a[i]==a[j] for i,j in es) for a in product(range(r),repeat=ell))


def ell_for(n,k):return max(j for j in range(2,n+1) if comb(j,2)<=k)


def lp_on_support(n,r,support):
    # Maximize min_{labeling} sum_i u_i loss_i, u is any distribution on this support.
    es=[e for i,e in enumerate(masks(n)) if support>>i&1];m=len(es)
    rows=sorted(set(tuple(int(a[i]==a[j]) for i,j in es) for a in product(range(r),repeat=n)))
    A=np.array([[-v for v in row]+[1] for row in rows],dtype=float)
    c=np.array([0]*m+[-1],dtype=float);eq=np.array([[1]*m+[0]],dtype=float)
    z=linprog(c,A_ub=A,b_ub=np.zeros(len(rows)),A_eq=eq,b_eq=[1],bounds=[(0,None)]*m+[(None,None)],method='highs')
    assert z.success,z.message
    w=[F(float(v)).limit_denominator(10000) for v in z.x[:-1]];v=F(float(z.x[-1])).limit_denominator(10000)
    # Independent rational primal/dual checker. Dual is a probability mixture of labelings.
    y=[F(float(-a)).limit_denominator(10000) for a in z.ineqlin.marginals]
    def check(w,v,y):
        return (min(w)>=0 and sum(w)==1 and min(y)>=0 and sum(y)==1
                and all(sum(a*b for a,b in zip(w,row))>=v for row in rows)
                and all(sum(p*row[j] for p,row in zip(y,rows))<=v for j in range(m)))
    assert check(w,v,y),(n,r,support,z.x,z.ineqlin.marginals)
    bad=y[:];bad[0]+=1;assert not check(w,v,bad)
    return v,len(rows),m


def clique_controls():
    rng=random.Random(SEED+1);families=[];stats={k:0 for k in ['support_profiles','exhaustive_profiles','sampled_profiles','proper_color_edge_checks','lp_profiles','lp_primal_inequalities','lp_dual_coefficients','clique_weight_checks','local_assignment_profiles','corrupted_lp_certificates_rejected']}
    for n in range(3,8):
        M=comb(n,2);es=masks(n)
        # Frozen supports reused across r, all subsets for n<=5; unique sample within each size otherwise.
        if n<=5: supports=list(range(1,1<<M))
        else:
            supports=[]
            for k in range(1,M+1):
                seen=set();target=min(16,comb(M,k))
                while len(seen)<target:seen.add(sum(1<<i for i in rng.sample(range(M),k)))
                supports.extend(sorted(seen))
        colorings={}
        for mask in supports:
            k=mask.bit_count();ell=ell_for(n,k)
            chi,cut,a=next((chi,cut,a) for chi,cut,a in partitions(n) if mask&~cut==0)
            assert chi<=ell and all(a[u]!=a[v] for j,(u,v) in enumerate(es) if mask>>j&1)
            colorings[mask]=(chi,a)
        for r in (2,3):
            if r>=n:continue
            full=F(local_min(n,r),M);stats['local_assignment_profiles']+=1
            hierarchy=[];lp_by_size={}
            for mask,(chi,a) in colorings.items():
                k=mask.bit_count();ell=ell_for(n,k)
                bound,_,_=balanced_labelings(ell,r)
                # Since every present edge joins distinct slots in the ell-color palette,
                # its expected loss under the verified balanced labeling mixture is bound.
                assert chi<=ell and all(0<=a[u]<ell and 0<=a[v]<ell and a[u]!=a[v] for j,(u,v) in enumerate(es) if mask>>j&1)
                stats['support_profiles']+=1;stats['proper_color_edge_checks']+=k
                stats['exhaustive_profiles' if n<=5 else 'sampled_profiles']+=1
                if n<=4:
                    val,rows,m=lp_on_support(n,r,mask);assert val<=bound
                    lp_by_size[k]=max(lp_by_size.get(k,F(0)),val)
                    stats['lp_profiles']+=1;stats['lp_primal_inequalities']+=rows;stats['lp_dual_coefficients']+=m;stats['corrupted_lp_certificates_rejected']+=1
            for k in range(1,M+1):
                ell=ell_for(n,k);b,_,_=balanced_labelings(ell,r)
                # Lower certificate: fractional copies of every ell-clique, exact mass conservation.
                incidence=[0]*M
                for S in combinations(range(n),ell):
                    S=set(S)
                    for j,(u,v) in enumerate(es):incidence[j]+=int(u in S and v in S)
                piece=F(1,M*comb(n-2,ell-2))
                assert all(piece*c==F(1,M) for c in incidence)
                stats['clique_weight_checks']+=M
                lv=F(local_min(ell,r),1);assert comb(n,ell)*piece*lv==b
                stats['local_assignment_profiles']+=1
                if n<=4:assert max(v for j,v in lp_by_size.items() if j<=k)==b
                hierarchy.append({'k':k,'ell':ell,'value':str(b)})
            assert hierarchy[-1]['value']==str(full) and hierarchy[0]['value']=='0'
            detect=next(k['k'] for k in hierarchy if F(k['value'])>0)
            exact=next(k['k'] for k in hierarchy if F(k['value'])==full)
            assert detect==comb(r+1,2)
            if r==2:assert exact==comb(n if n%2 else n-1,2)
            families.append({'n':n,'labels':r,'edges':M,'global':str(full),'detection_order':detect,'exact_value_order':exact,'supports_checked':len(supports),'hierarchy':hierarchy})
    # Boundary: each vertex has its own label, hence all regrets zero.
    for n in range(3,6):assert local_min(n,n)==0
    return families,stats


def run():
    inv=inventory_controls();graphs,stats=clique_controls()
    return {'seed':SEED,'versions':{'numpy':np.__version__,'scipy':scipy.__version__},
            'inventory_summary':{'instances':len(inv),'strict_fractional_gain':sum(F(c['gap'])>0 for c in inv),
             'groups_checked':sum(c['groups'] for c in inv),'weight_checks':sum(c['weight_checks'] for c in inv),
             'breakpoint_checks':sum(c['breakpoint_checks'] for c in inv),'corrupted_weights_rejected':len(inv),
             'mean_gap':str(sum(F(c['gap']) for c in inv)/len(inv)),
             'max_gap':str(max(F(c['gap']) for c in inv))},
            'graph_summary':stats,'inventory':inv,'cliques':graphs}

if __name__=='__main__':print(json.dumps(run(),indent=2))
