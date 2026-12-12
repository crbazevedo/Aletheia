"""M05: proof-trace anti-unification in a small equational rewrite calculus."""
from collections import defaultdict, deque
from itertools import product
import json

V = lambda x: ('v', x)
M = lambda x: ('?', x)
E, Z = ('one',), ('zero',)
Mul = lambda x,y: ('mul',x,y)
Add = lambda x,y: ('add',x,y)
X,Y,W = map(M, 'xyw')
MONOID = {'assoc_m':(Mul(Mul(X,Y),W),Mul(X,Mul(Y,W))),
          'left_m':(Mul(E,X),X),'right_m':(Mul(X,E),X)}
SEMIRING = {**MONOID,'assoc_a':(Add(Add(X,Y),W),Add(X,Add(Y,W))),
            'left_a':(Add(Z,X),X),'right_a':(Add(X,Z),X),
            'zero_l':(Mul(Z,X),Z),'zero_r':(Mul(X,Z),Z),
            'dist_l':(Mul(Add(X,Y),W),Add(Mul(X,W),Mul(Y,W))),
            'dist_r':(Mul(X,Add(Y,W)),Add(Mul(X,Y),Mul(X,W)))}
SIGNATURE = {'one':0,'zero':0,'mul':2,'add':2}


def valid(t):
    if not isinstance(t,tuple) or not t:
        return False
    if t[0] in ('v','?'):
        return len(t)==2 and isinstance(t[1],str) and bool(t[1])
    return t[0] in SIGNATURE and len(t)==1+SIGNATURE[t[0]] and all(map(valid,t[1:]))


def size(t):
    return 1 if t[0] in ('v','?') else 1+sum(map(size,t[1:]))


def names(t,kind='?'):
    if t[0] in ('v','?'):
        return {t[1]} if t[0]==kind else set()
    return set().union(*(names(a,kind) for a in t[1:]))


def substitute(t,env):
    if t[0]=='?': return env[t[1]]
    if t[0]=='v': return t
    return (t[0],*(substitute(a,env) for a in t[1:]))


def match(p,t,env=None):
    env={} if env is None else env
    if p[0]=='?':
        return env if env.setdefault(p[1],t)==t else None
    if p[0]=='v': return env if p==t else None
    if p[0]!=t[0] or len(p)!=len(t): return None
    for a,b in zip(p[1:],t[1:]):
        if match(a,b,env) is None: return None
    return env


def positions(t,path=()):
    yield path,t
    if t[0] not in ('v','?'):
        for i,a in enumerate(t[1:]): yield from positions(a,path+(i,))


def at(t,path):
    for i in path:
        if t[0] in ('v','?') or type(i) is not int or not 0<=i<len(t)-1:
            raise ValueError('bad path')
        t=t[i+1]
    return t


def replace(t,path,value):
    if not path: return value
    i=path[0]+1
    return t[:i]+(replace(t[i],path[1:],value),)+t[i+1:]


def step(rule,path,env):
    return (rule,path,tuple(sorted(env.items())))


def trace(states,steps):
    return (tuple(states),tuple(steps))


def check(proof,axioms):
    """Small checker: instantiate trusted primitive axioms and check context exactly."""
    states,steps=proof
    if not states or len(states)!=len(steps)+1 or not all(map(valid,states)):
        raise ValueError('malformed trace')
    for src,dst,(rule,path,bindings) in zip(states,states[1:],steps):
        if rule not in axioms: raise ValueError('unknown primitive')
        lhs,rhs=axioms[rule]; env=dict(bindings)
        if len(env)!=len(bindings) or set(env)!=names(lhs) or not all(map(valid,env.values())):
            raise ValueError('bad explicit substitution')
        if not names(rhs)<=names(lhs) or at(src,path)!=substitute(lhs,env):
            raise ValueError('axiom instance mismatch')
        if replace(src,path,substitute(rhs,env))!=dst:
            raise ValueError('incorrect successor')
    return states[-1]


def schema(proof,axioms):
    check(proof,axioms)
    states,steps=proof
    available=names(states[0])
    if any(not names(t)<=available for t in states) or any(not names(t)<=available for _,_,bs in steps for _,t in bs):
        raise ValueError('unbound schema variable')
    if len(steps)<2 or states[0]==states[-1]: raise ValueError('trivial schema')
    return proof


def derive(states,schedule,axioms):
    steps=[]
    for src,(rule,path) in zip(states,schedule):
        env=match(axioms[rule][0],at(src,path))
        if env is None: raise ValueError('generalized redex not an axiom instance')
        steps.append(step(rule,path,env))
    return schema(trace(states,steps),axioms)


def schedule(proof): return tuple((r,p) for r,p,_ in proof[1])


def antiunify(vectors):
    """Simultaneous syntactic LGG with one memo across all corresponding states."""
    if not vectors or not vectors[0] or any(len(v)!=len(vectors[0]) for v in vectors):
        raise ValueError('unaligned vectors')
    if any(not valid(t) or names(t) for v in vectors for t in v):
        raise ValueError('anti-unification requires rigid source terms')
    memo={}
    def walk(ts):
        if all(t==ts[0] for t in ts): return ts[0]
        head=ts[0][0]
        if head not in ('v','?') and all(t[0]==head and len(t)==len(ts[0]) for t in ts):
            return (head,*(walk(args) for args in zip(*(t[1:] for t in ts))))
        if ts not in memo: memo[ts]=M('g'+str(len(memo)))
        return memo[ts]
    result=tuple(walk(tuple(ts)) for ts in zip(*vectors))
    envs=[{m[1]:ts[i] for ts,m in memo.items()} for i in range(len(vectors))]
    return result,envs


def abstract(states):
    env={x:M('a'+str(i)) for i,x in enumerate(sorted(set().union(*(names(t,'v') for t in states))))}
    def walk(t):
        if t[0]=='v': return env[t[1]]
        return (t[0],*(walk(a) for a in t[1:]))
    return tuple(map(walk,states))


def expand(src,path,lemma,env,axioms):
    states,steps=lemma; result=[src]; expanded=[]
    for dst,(rule,local,bindings) in zip(states[1:],steps):
        result.append(replace(src,path,substitute(dst,env)))
        expanded.append(step(rule,path+local,{k:substitute(t,env) for k,t in bindings}))
    p=trace(result,expanded);check(p,axioms)
    return p


def search(start,goal,axioms,library=(),depth=3,cap=6000,bound=80):
    if not valid(start) or not valid(goal): raise ValueError('bad goal')
    rules=[(r,l,h,None) for r,(l,h) in axioms.items()]
    for i,p in enumerate(library):
        schema(p,axioms);rules.append(('lemma'+str(i),p[0][0],p[0][-1],p))
    if size(start)>bound or size(goal)>bound:
        return None,{'transitions':0,'matches':0,'reason':'size','macro_steps':0,'calls':[]}
    indexed=defaultdict(list)
    for r in rules: indexed[r[1][0]].append(r)
    todo=deque([(start,0)]); parents={start:None}; work=attempts=0
    found=start==goal; stop=False
    while todo and not found and not stop:
        src,d=todo.popleft()
        if d>=depth: continue
        for path,redex in positions(src):
            for r,l,h,lemma in indexed[redex[0]]+(indexed['?'] if redex[0]!='?' else []):
                attempts+=1;env=match(l,redex)
                if env is None: continue
                if work>=cap: stop=True;break
                work+=1;dst=replace(src,path,substitute(h,env))
                if size(dst)>bound or dst in parents: continue
                # Macro search must obey the same bound at every primitive state.
                if lemma is not None and any(size(replace(src,path,substitute(t,env)))>bound for t in lemma[0]):
                    continue
                parents[dst]=(src,path,r,env,lemma)
                if dst==goal: found=True;break
                todo.append((dst,d+1))
            if found or stop: break
    result={'transitions':work,'matches':attempts,'reason':'solved' if found else 'cap' if stop else 'depth','macro_steps':0,'calls':[]}
    if not found: return None,result
    chain=[];dst=goal
    while parents[dst] is not None:
        src,path,r,env,lemma=parents[dst];chain.append((src,dst,path,r,env,lemma));dst=src
    states=[start];steps=[]
    for src,dst,path,r,env,lemma in reversed(chain):
        p=expand(src,path,lemma,env,axioms) if lemma is not None else trace((src,dst),(step(r,path,env),))
        if p[0][-1]!=dst: raise ValueError('macro expansion target mismatch')
        states.extend(p[0][1:]);steps.extend(p[1]);result['calls'].append(r)
    proof=trace(states,steps);check(proof,axioms)
    result['macro_steps']=len(chain);result['primitive_steps']=len(steps)
    return proof,result


def fragments(proofs):
    groups=defaultdict(list)
    for i,(states,steps) in enumerate(proofs):
        for a in range(len(steps)):
            for k in range(2,min(4,len(steps)-a)+1):
                p=trace(states[a:a+k+1],steps[a:a+k]);groups[schedule(p)].append((i,p))
    return groups


def induce(proofs,axioms,cap=24):
    groups=fragments(proofs);out={};stats={}
    for method in ('exact','abstract','lgg'):
        ranked={};proposed=rejected=work=0
        for sc,items in groups.items():
            unique=sorted({p[0] for _,p in items},key=repr)
            if method=='lgg':
                if len(unique)<2 or len({i for i,_ in items})<2: continue
                general,envs=antiunify(unique)
                assert all(tuple(substitute(t,e) for t in general)==s for s,e in zip(unique,envs))
                candidates=[general]
            else: candidates=unique if method=='exact' else sorted(set(map(abstract,unique)),key=repr)
            for states in candidates:
                proposed+=1
                try: p=derive(states,sc,axioms)
                except (ValueError,KeyError): rejected+=1;continue
                support=set()
                for i,original in items:
                    work+=1;env=match(states[0],original[0][0])
                    if env is not None and all(substitute(t,env)==u for t,u in zip(states,original[0])): support.add(i)
                if support: ranked[p]=max(ranked.get(p,0),len(support))
        chosen=sorted(ranked,key=lambda p:(-ranked[p]*(len(p[1])-1),-ranked[p],sum(map(size,p[0])),repr(p)))[:cap]
        out[method]=tuple(chosen);stats[method]={'proposed':proposed,'rejected':rejected,'support_checks':work,'eligible':len(ranked),
                       'selected':len(chosen),'body_nodes':sum(size(t) for p in chosen for t in p[0]),'support':[ranked[p] for p in chosen]}
    return out,stats


def dag(proofs):
    """Hash-cons checked proof prefixes; every nonroot refers to a prior node."""
    nodes=[];index={};goals=[]
    def put(key):
        if key not in index: index[key]=len(nodes);nodes.append(key)
        return index[key]
    for states,steps in proofs:
        root=prev=put((None,None,states[0]))
        for dst,s in zip(states[1:],steps): prev=put((prev,s,dst))
        goals.append((root,prev,states[0],states[-1]))
    return {'nodes':nodes,'goals':goals}


def check_dag(d,axioms):
    nodes=d['nodes'];roots=[]
    for i,(parent,s,dst) in enumerate(nodes):
        if not valid(dst): raise ValueError('invalid DAG term')
        if parent is None:
            if s is not None: raise ValueError('root step')
            roots.append(i)
        else:
            if type(parent) is not int or not 0<=parent<i: raise ValueError('cycle or bad reference')
            check(trace((nodes[parent][2],dst),(s,)),axioms);roots.append(roots[parent])
    for root,end,lhs,rhs in d['goals']:
        if not 0<=root<len(nodes) or not 0<=end<len(nodes) or roots[end]!=root or nodes[root][2]!=lhs or nodes[end][2]!=rhs:
            raise ValueError('goal mismatch')
    return len(d['goals'])


def right(xs):
    return xs[0] if len(xs)==1 else Mul(xs[0],right(xs[1:]))


def left(xs):
    return xs[0] if len(xs)==1 else Mul(left(xs[:-1]),xs[-1])


def templates(theory):
    if theory=='monoid':
        return (
            lambda u,v,w,r,s,t:(Mul(Mul(Mul(E,u),E),Mul(E,Mul(v,E))),Mul(u,v)),
            lambda u,v,w,r,s,t:(left((u,v,w,r,s,t)),right((u,v,w,r,s,t))),
            lambda u,v,w,r,s,t:(Mul(Mul(Mul(E,u),Mul(v,E)),Mul(w,E)),right((u,v,w))))
    return (
        lambda u,v,w,r,s,t:(Mul(Add(Mul(u,E),Mul(E,v)),Add(w,Z)),Add(Mul(u,w),Mul(v,w))),
        lambda u,v,w,r,s,t:(Mul(Add(u,Add(v,w)),Add(r,s)),Add(Add(Mul(u,r),Mul(u,s)),Add(Add(Mul(v,r),Mul(v,s)),Add(Mul(w,r),Mul(w,s))))),
        lambda u,v,w,r,s,t:(Mul(Add(Mul(u,E),Add(Z,v)),Add(w,Z)),Add(Mul(u,w),Mul(v,w))))


def tasks(theory):
    source=[];held=[]
    for j,fn in enumerate(templates(theory)):
        for i in range(3):
            args=[V(f's{j}{i}_{k}') for k in range(6)]
            # complementary compound positions; never all plain variables
            for k in range(i,6,3): args[k]=Mul(args[k],V(f'suffix{j}{i}_{k}'))
            source.append((f'train{j}_{i}',*fn(*args)))
        for i in range(3):
            args=[V(f'h{j}{i}_{k}') for k in range(6)]
            if i==1: args[0]=Mul(args[0],V(f'compound{j}'))
            a,b=fn(*args)
            if i==2:
                op=Mul if theory=='monoid' else Add
                a,b=op(V(f'context{j}'),a),op(V(f'context{j}'),b)
            held.append((f'held{j}_{i}',a,b))
    return source,held


def experiment(theory):
    axioms=MONOID if theory=='monoid' else SEMIRING
    source,held=tasks(theory);training=[];source_rows=[]
    for label,a,b in source:
        p,m=search(a,b,axioms,depth=8);source_rows.append({'id':label,'start':a,'goal':b,'metrics':m,'proof':p})
        if p: training.append(p)
    libs,stats=induce(training,axioms);rows=[];all_proofs=list(training)
    for label,a,b in held:
        results={}
        for method,lib,depth in [('direct',(),3),('exact',libs['exact'],3),('abstract',libs['abstract'],3),('lgg',libs['lgg'],3),('direct8',(),8)]:
            p,m=search(a,b,axioms,lib,depth);results[method]={'metrics':m,'proof':p}
            if p: all_proofs.append(p)
        rows.append({'id':label,'start':a,'goal':b,'methods':results})
    summary={}
    for method in ('direct','exact','abstract','lgg','direct8'):
        ms=[r['methods'][method]['metrics'] for r in rows]
        summary[method]={'solved':sum(m['reason']=='solved' for m in ms),'transitions':sum(m['transitions'] for m in ms),
                         'matches':sum(m['matches'] for m in ms),'primitive_steps':sum(m.get('primitive_steps',0) for m in ms),
                         'compressed_steps':sum(m['macro_steps'] for m in ms),'lemma_calls':sum(c.startswith('lemma') for m in ms for c in m['calls'])}
    graph=dag(all_proofs);check_dag(graph,axioms)
    return {'theory':theory,'source':source_rows,'library_stats':stats,'libraries':libs,'held':rows,'summary':summary,
            'dag':graph,'dag_stats':{'nodes':len(graph['nodes']),'goals':len(graph['goals']), 'unshared_nodes':sum(len(p[0]) for p in all_proofs)}}


def negative_control():
    a,b=V('a'),V('b')
    p=trace((Mul(Z,a),Z),(step('zero_l',(),{'x':a}),))
    q=trace((Mul(b,Z),Z),(step('zero_r',(),{'x':b}),))
    check(p,SEMIRING);check(q,SEMIRING)
    generalized,envs=antiunify([p[0],q[0]])
    # Natural-number semiring restricted to explicit witness: both metas equal 1.
    env={x:E for x in sorted(names(generalized[0]))}
    def evaluate(t):
        if t==E:return 1
        if t==Z:return 0
        return evaluate(t[1])*evaluate(t[2]) if t[0]=='mul' else evaluate(t[1])+evaluate(t[2])
    witness=[evaluate(substitute(t,env)) for t in generalized]
    found,m=search(*generalized,SEMIRING,depth=8)
    if found is not None or witness[0]==witness[1]:raise AssertionError('negative control failed')
    return {'source_proofs':[p,q],'generalized_endpoints':generalized,'instance':env,'natural_values':witness,'proof_search':m}


def run():
    return {'scope':'symbolic first-order rewriting relative to supplied axioms; no Lean certification',
            'experiments':[experiment(t) for t in ('monoid','semiring')],'negative_control':negative_control()}


if __name__=='__main__': print(json.dumps(run(),indent=2))
