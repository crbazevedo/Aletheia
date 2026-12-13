"""Exact finite quartet interfaces; Boolean rectangle-cover compatibility."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from random import Random
import json


def indices(bits):
    while bits:
        b = bits & -bits
        bits -= b
        yield b.bit_length() - 1


def union(values):
    out = 0
    for value in values:
        out |= value
    return out


class BudgetExceeded(Exception):
    pass


class Quartet:
    """Two hidden vertices, two visible leaves per side, at most six tuples per side.

    The same leaf alphabet sizes are used on both sides. The relation is a
    nonzero integer bit mask in row-major order. Families are support masks;
    a central edge is allowed only when its full product is in the relation.
    """
    def __init__(self, a, b):
        if type(a) is not int or type(b) is not int or min(a,b)<1 or a*b>6:
            raise ValueError('supported side size is 1..6')
        self.a, self.b, self.n = a,b,a*b
        n=self.n
        self.full=(1<<n)-1
        self.supports=tuple(sorted({sum(1<<(b*x+y) for x in indices(A) for y in indices(B))
                                    for A in range(1,1<<a) for B in range(1,1<<b)}))
        self.box=tuple(tuple(sum(1<<(n*x+y) for x in indices(u) for y in indices(v))
                             for v in range(1<<n)) for u in range(1<<n))
        self.small=len(self.supports)<=9
        if self.small:
            self.families=tuple(self.side(f) for f in range(1<<len(self.supports)))
            self.sizes=tuple(sum(1<<f for f,F in enumerate(self.families) if len(F)==k)
                             for k in range(len(self.supports)+1))
            self.closure=tuple(tuple(union(u for u in F if u&m==u) for m in range(1<<n)) for F in self.families)
            self.local=tuple(sum(1<<f for f,C in enumerate(self.closure) if C[m]==m) for m in range(1<<n))

    def validate(self,T):
        if type(T) is not int or not 0<T<1<<(self.n*self.n):
            raise ValueError('invalid nonempty relation')

    def side(self,F):
        if type(F) is not int or not 0<=F<1<<len(self.supports):
            raise ValueError('invalid support family')
        return tuple(self.supports[i] for i in indices(F))

    def rows(self,T):return tuple(T>>(self.n*a)&self.full for a in range(self.n))

    def transpose(self,T):
        return sum(1<<(self.n*b+a) for a,b in product(range(self.n),repeat=2) if T>>(self.n*a+b)&1)

    def common(self,rows,u):
        out=self.full
        for a in indices(u):out &= rows[a]
        return out

    def boxes(self,T):
        rows=self.rows(T)
        return tuple(self.box[u][self.common(rows,u)] for u in self.supports)

    def minimum_dp(self,T,cap=100_000):
        # Independent local set-cover DP using visible-cell masks. It does not
        # use the support-family enumeration or its precomputed closure table.
        self.validate(T)
        n=self.n; boxes=[]
        for U in self.supports:
            rect=0
            for b in range(n):
                cells=[n*a+b for a in indices(U)]
                if all(T>>p&1 for p in cells):rect|=sum(1<<p for p in cells)
            boxes.append(rect)
        visited=0
        @lru_cache(None)
        def dp(left):
            nonlocal visited
            visited+=1
            if visited>cap:raise BudgetExceeded('local DP cap')
            if not left:return 0
            p=next(indices(left))
            return 1+min(dp(left&~r) for r in boxes if r>>p&1)
        return dp(T)

    def minimum_covers(self,T,cap=100_000):
        self.validate(T)
        if self.small:
            bits=(1<<len(self.families))-1
            for m in self.rows(self.transpose(T)):bits &= self.local[m]
            for k,ks in enumerate(self.sizes):
                if bits&ks:
                    return k,tuple(indices(bits&ks)),0
            raise AssertionError('missing singleton cover')
        boxes=self.boxes(T)
        options={p:tuple(i for i,r in enumerate(boxes) if r>>p&1) for p in indices(T)}
        best=self.n; solutions=set(); seen=set()
        def visit(selected,covered):
            nonlocal best
            if selected in seen:return
            seen.add(selected)
            if len(seen)>cap:raise BudgetExceeded('cover-family cap')
            k=selected.bit_count()
            if covered==T:
                if k<best:best=k;solutions.clear()
                if k==best:solutions.add(selected)
                return
            if k>=best:return
            p=min(indices(T&~covered),key=lambda p:len(options[p]))
            for i in sorted(options[p],key=lambda i:(-(boxes[i]&~covered).bit_count(),i)):
                visit(selected|1<<i,covered|boxes[i])
        visit(0,0)
        if not solutions:raise AssertionError('missing singleton cover')
        return best,tuple(sorted(solutions)),len(seen)

    def realized(self,T,L,R):
        rows=self.rows(T)
        if self.small:
            return union(self.box[u][self.closure[R][self.common(rows,u)]] for u in self.families[L])
        V=self.side(R)
        return union(self.box[u][union(v for v in V if v&self.common(rows,u)==v)] for u in self.side(L))

    def compatible(self,T,Ls,Rs,cap=1_000_000):
        self.validate(T)
        Ls,Rs=tuple(Ls),tuple(Rs)
        for F in (*Ls,*Rs):self.side(F)
        count=0
        for L in Ls:
            for R in Rs:
                count+=1
                if count>cap:raise BudgetExceeded('joint-pair cap')
                if self.realized(T,L,R)==T:return (L,R),count
        return None,count

    def raw_accept(self,T,L,R,central=None):
        """Direct evaluation of the original five edge tables, not the bitset join."""
        self.validate(T)
        def decode(u):
            pts=[divmod(i,self.b) for i in indices(u)]
            return {a for a,b in pts},{b for a,b in pts}
        left=[decode(u) for u in self.side(L)];right=[decode(v) for v in self.side(R)]
        def cell(a,b,c,d):return self.n*(self.b*a+b)+self.b*c+d
        if central is None:
            central=[(i,j) for i,(A,B) in enumerate(left) for j,(C,D) in enumerate(right)
                     if all(T>>cell(a,b,c,d)&1 for a,b,c,d in product(A,B,C,D))]
        else:central=list(central)
        if any(type(i) is not int or type(j) is not int or not 0<=i<len(left) or not 0<=j<len(right) for i,j in central):
            raise ValueError('invalid central edge')
        out=0
        for a,b,c,d in product(range(self.a),range(self.b),range(self.a),range(self.b)):
            if any(a in left[i][0] and b in left[i][1] and c in right[j][0] and d in right[j][1] for i,j in central):
                out|=1<<cell(a,b,c,d)
        return out,central

    def all_covers(self,T,lo,hi,cap=100_000):
        boxes=self.boxes(T);out={};count=0
        viable=[i for i,r in enumerate(boxes) if r]
        for k in range(lo,hi+1):
            rows=[]
            for I in combinations(viable,k):
                count+=1
                if count>cap:raise BudgetExceeded('cardinality enumeration cap')
                if union(boxes[i] for i in I)==T:rows.append(sum(1<<i for i in I))
            out[k]=tuple(rows)
        return out

    def exact_minima(self,T):
        A,L,vl=self.minimum_covers(T);U=self.transpose(T);B,R,vr=self.minimum_covers(U)
        if (A,B)!=(self.minimum_dp(T),self.minimum_dp(U)):
            raise AssertionError('local minimum mismatch')
        w,checks=self.compatible(T,L,R)
        if w is not None and self.raw_accept(T,*w)[0]!=T:raise AssertionError('raw realization mismatch')
        return A,B,L,R,w,checks,vl+vr

    def witness(self,T,A,B,L,R):
        left=self.all_covers(T,1,self.n);right=self.all_covers(self.transpose(T),1,self.n)
        if any(left[k] for k in range(1,A)) or any(right[k] for k in range(1,B)) or set(left[A])!=set(L) or set(right[B])!=set(R):
            raise AssertionError('minimum-family enumeration mismatch')
        misses=[]
        for l in L:
            for r in R:
                got,central=self.raw_accept(T,l,r)
                if got==T or got&T!=got or got!=self.realized(T,l,r):raise AssertionError('invalid obstruction')
                misses.append({'left':self.side(l),'right':self.side(r),'central':central,'uncovered':list(indices(T&~got))})
        pareto=[]
        for a in range(A,self.n+1):
            for b in range(B,self.n+1):
                if any(p['sizes'][0]<=a and p['sizes'][1]<=b for p in pareto):continue
                w,_=self.compatible(T,left[a],right[b])
                if w:
                    l,r=w;got,central=self.raw_accept(T,l,r)
                    if got!=T:raise AssertionError('bad realization')
                    pareto.append({'sizes':[a,b],'left':self.side(l),'right':self.side(r),'central':central})
        if not pareto:raise AssertionError('singleton realization missing')
        return {'mask':T,'tuples':list(indices(T)),'local_minima':[A,B],
                'left_minimum_covers':len(L),'right_minimum_covers':len(R),'incompatible_pairs':misses,'pareto':pareto,
                'all_cover_counts':{'left':{k:len(v) for k,v in left.items()},'right':{k:len(v) for k,v in right.items()}}}


def controls():
    q=Quartet(2,2);T=sum(1<<i for i in range(16) if i.bit_count()%2==0)
    a,b,L,R,w,_,_=q.exact_minima(T)
    assert w is not None
    l,r=w;got,central=q.raw_accept(T,l,r)
    assert got==T and q.raw_accept(T,l,r,[])[0]!=T
    assert q.raw_accept(T,l,r,[(i,j) for i in range(len(q.side(l))) for j in range(len(q.side(r)))])[0]!=T
    assert q.raw_accept(T,l&(l-1),r)[0]!=T
    for args in [(0,l,r),(1<<16,l,r),(T,1<<len(q.supports),r)]:
        try:q.raw_accept(*args)
        except ValueError:pass
        else:raise AssertionError('malformed input accepted')
    return 'passed'


def binary():
    q=Quartet(2,2);hist=Counter();bad=[];groups=0;checks=0
    for T in range(1,1<<16):
        a,b,L,R,w,n,_=q.exact_minima(T);hist[a,b]+=1;checks+=n
        if w is None:bad.append((T,a,b,L,R))
        if T&1 and all(T>>(x^y)&1 for x,y in product(indices(T),repeat=2)):
            groups+=1
            if w is None:raise AssertionError('group control failed')
    assert groups==67
    return {'relations':65535,'group_controls':groups,'local_minimum_histogram':{f'{a},{b}':n for (a,b),n in sorted(hist.items())},
            'obstruction_count':len(bad),'joint_pairs_tested':checks,
            'raw_positive_checks':65535-len(bad),'witness':q.witness(*min(bad,key=lambda r:(r[0].bit_count(),r[0]))) if bad else None}


def expanded():
    q=Quartet(2,3);rng=Random(20261);generated=[]
    for density in (.3,.5,.7):
        for _ in range(128):generated.append(('bernoulli',sum(1<<i for i in range(36) if rng.random()<density)))
    for _ in range(512):
        T=union(q.box[rng.choice(q.supports)][rng.choice(q.supports)] for _ in range(rng.randint(2,8)))
        generated.append(('box-union',T))
    seen=set();status=Counter();by_generator=Counter();conflicts=[];checks=visits=0;unresolved=[]
    for kind,T in generated:
        if not T:status['empty']+=1;continue
        if T in seen:status['duplicate']+=1;continue
        seen.add(T);by_generator[kind]+=1
        try:
            a,b,L,R,w,n,v=q.exact_minima(T);checks+=n;visits+=v
            if w is None:status['obstruction']+=1;conflicts.append((T,a,b,L,R,kind))
            else:status['attainable']+=1
        except BudgetExceeded as e:
            status['unresolved']+=1;unresolved.append({'kind':kind,'mask':T,'reason':str(e)})
    out={'support_types':len(q.supports),'generated':len(generated),'distinct_nonempty':len(seen),'by_generator':dict(by_generator),'counts':dict(status),
         'joint_pairs_tested':checks,'cover_partial_families_visited':visits,'unresolved':unresolved}
    if conflicts:
        T,a,b,L,R,kind=min(conflicts,key=lambda r:(r[0].bit_count(),r[0]))
        try:
            out['witness']={**q.witness(T,a,b,L,R),'generator':kind}
        except BudgetExceeded as e:
            out['witness_unresolved']=str(e)
        out['all_obstructions']=[{'mask':r[0],'local_minima':r[1:3],'generator':r[-1]} for r in conflicts]
    return out


def run():
    b=binary();e=expanded();c=controls()
    return {'status':'unresolved' if e['unresolved'] or 'witness_unresolved' in e else 'development','binary':b,'expanded':e,'controls':c}


if __name__=='__main__':
    r=run();print(json.dumps(r,indent=2))
    if r['status']=='unresolved':raise SystemExit(1)
