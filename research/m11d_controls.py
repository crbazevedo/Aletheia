"""M11-D fixed development controls; exact integer arithmetic, no external dependencies."""
import itertools
import json

def tr(A): return list(map(list,zip(*A)))
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def mm(A,B): return [[dot(r,c) for c in tr(B)] for r in A]
def outer(x,y): return [[a*b for b in y] for a in x]
def contraction(f,M,g): return dot(mm([f],M)[0],g)
def nonnegative(A): return all(x>=0 for r in A for x in r)
def inside_tri(x): return x[0]>=x[1]>=0

def triangular():
    A=[[1,1],[0,1]]; B=tr(A); M=[[1,1],[1,0]]; f=[1,-1]; x=[1,1]; u=[0,1]
    P=[[0,1],[1,0]]; Q=tr(P)
    assert mm(A,P)==M==mm(Q,B)
    assert all(inside_tri(v) for v in M+tr(M))
    assert all(dot(f,a)>=0 for a in tr(A))
    assert contraction(f,M,f)==-1
    assert M==[[a-b for a,b in zip(r,s)] for r,s in zip(outer(x,x),outer(u,u))]
    # Explicit one-sided observation extension fails row/column membership.
    fM=mm([f],M)[0]; Mf=mm(M,[[v] for v in f]);
    assert not inside_tri(fM) and not inside_tri([r[0] for r in Mf])
    # At t=1/2, twice the nonnegative coupling has off-diagonal ones.
    H2=[[0,1],[1,0]]; N2=mm(mm(A,H2),B)
    assert all(m<=n<=2*m for r,s in zip(M,N2) for m,n in zip(r,s))
    # Corruption controls: a product state cannot be separated; wrong-sign functional not dual positive.
    assert contraction(f,outer(x,x),f)==0
    assert any(dot([-v for v in f],a)<0 for a in tr(A))
    return {'local_membership':True,'missing_pair_value':-1,'left_augmented_row':fM,'right_augmented_column':[r[0] for r in Mf], 'twice_retained_matrix':N2,'retention_exact':'1/2 (upper bound written in report)','corruption_controls':2}

def pr_box():
    labels=list(itertools.product(range(2),repeat=2)) # setting,outcome
    strategies=list(itertools.product(range(2),repeat=2))
    columns=[[int(a==s[x]) for x,a in labels] for s in strategies]
    M=[[int((a^b)==x*y) for y,b in labels] for x,a in labels]
    def square(v): return min(v)>=0 and v[0]+v[1]==v[2]+v[3]
    assert all(square(v) for v in M+tr(M))
    def witness(N):
        mass00=sum(N[i][j] for i in range(2) for j in range(2))
        chsh=sum((-1)**(a^b^ (x*y))*N[i][j] for i,(x,a) in enumerate(labels) for j,(y,b) in enumerate(labels))
        return 2*mass00-chsh
    outcomes=[]; forbidden=[]
    for a,b in itertools.product(columns,repeat=2):
        N=outer(a,b); w=witness(N); outcomes.append(w)
        forbidden.append(sum(n for row,mrow in zip(N,M) for n,m in zip(row,mrow) if m==0))
    assert min(outcomes)==0 and max(outcomes)==4 and len(outcomes)==16
    assert min(forbidden)>=1 and witness(M)==-4
    assert witness(outer(columns[0],columns[0]))>=0
    assert any(-w<0 for w in outcomes)
    return {'local_membership':True,'deterministic_strategies_checked':16,'separator_values':outcomes,'forbidden_support_counts':forbidden,'pr_separator_value':witness(M),'retention_exact':0,'corruption_controls':2}

if __name__=='__main__':
    print(json.dumps({'triangular':triangular(),'no_signalling':pr_box()},indent=2,sort_keys=True))
