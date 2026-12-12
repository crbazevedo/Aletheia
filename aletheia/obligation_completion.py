"""Development-only exact refinement of invariant ideals from reachable path maps."""
from collections import deque
from itertools import product
from pathlib import Path
from statistics import median
from time import process_time
import argparse
import json
import sympy as sp
from . import invariant_ideals as inv

MAX_DEPTH, MAX_PATHS = 12, 128


def paths(m, depth=MAX_DEPTH, cap=MAX_PATHS):
    xs, _, init, updates, _ = m
    queue = deque([((), init)])
    seen = {init}
    count = 0
    while queue and count < cap:
        word, values = queue.popleft()
        count += 1
        yield word, values
        if len(word) < depth:
            for j, f in enumerate(updates):
                new = tuple(inv.substitution(p, xs, values) for p in f)
                if new not in seen and len(seen) < cap:
                    seen.add(new)
                    queue.append((word+(j,), new))


def coeffs(p, params):
    return sp.Poly(p, *params, domain=sp.QQ).as_dict() if params else ({(): p} if p else {})


def block(m, values, es):
    params = m[1]
    columns = [coeffs(inv.mono(values,e),params) for e in es]
    keys = sorted(set().union(*(set(c) for c in columns)))
    return keys, sp.Matrix([[c.get(k,0) for c in columns] for k in keys]) if keys else sp.zeros(0,len(es))


def specialize(p, params):
    """Construct a witness: a nonzero polynomial cannot vanish on every
    integer in a grid larger than its degree in one coordinate."""
    p = sp.expand(p)
    if p == 0:
        raise ValueError('zero polynomial has no distinguishing assignment')
    args = []
    for x in params:
        degree = int(sp.Poly(p,x).degree())
        for a in range(degree+1):
            q = sp.expand(p.subs(x,a))
            if q != 0:
                p = q; args.append(a); break
        else:
            raise AssertionError('nonzero specialization failed')
    return tuple(args)


def relations(kernel, xs, es):
    return [sp.expand(sum(c*inv.mono(xs,e) for c,e in zip(v,es) if c)) for v in kernel]


def active(m, depth=MAX_DEPTH, cap=MAX_PATHS):
    xs,params,_,_,d=m
    es=inv.exponents(len(xs),d)
    points={}; audit=[]; checked=0; fit_entries=0; coefficient_entries=0; cert_entries=0
    kernel=sp.eye(len(es)).columnspace()
    checkpoint=([], {'sound':True,'complete':False,'generators':[]}, {})
    for word,values in paths(m,depth,cap):
        checked+=1; keys,c=block(m,values,es); coefficient_entries+=c.rows*c.cols
        before=len(points)
        while kernel:
            vector=next((u for u in kernel if any(c*u)),None)
            if vector is None:break
            cv=c*vector
            p=sp.expand(sum(v*inv.mono(params,e) for e,v in zip(keys,cv) if v))
            args=specialize(p,params)
            state=tuple(inv.substitution(z,params,args) for z in values)
            witness={state:(args,word)}
            if state in points or not inv.replay(m,witness):raise AssertionError('invalid distinguishing witness')
            points.update(witness)
            mm=inv.matrix(points,es);fit_entries+=mm.rows*mm.cols
            kernel=mm.nullspace()
            if len(kernel)!=len(es)-len(points):raise AssertionError('rank failed to increase')
        if len(points)>before:
            g=list(inv.basis(relations(kernel,xs,es),xs))
            cert=inv.verify(m,points,g);cert_entries+=cert.get('certificate_matrix_entries',0)
            audit.append({'path':word,'rank':len(points),'new_witnesses':len(points)-before,
                          'sound':cert['sound'],'complete':cert['complete'],'reason':cert.get('reason')})
            if cert['sound']:
                checkpoint=(g,cert,dict(points))
                if cert['complete']:break
    g,cert,cert_points=checkpoint
    # An empty ideal is sound by construction even if no nonempty sample was examined.
    return {'certificate':cert,'sample_count':len(cert_points),'witnesses':[
        {'state':[str(v) for v in s],'parameters':list(args),'path':list(word)}
        for s,(args,word) in cert_points.items()], 'examined_paths':checked,
        'all_witnesses':len(points),'fit_entries':fit_entries,'coefficient_entries':coefficient_entries,
        'certificate_entries':cert_entries,'trace':audit}


def replay_map(m,word):
    """Coefficient-wise composition, separate from path generation."""
    xs,_,init,updates,_=m
    v=init
    for j in word:
        if type(j) is not int or not 0<=j<len(updates):raise ValueError('bad path')
        v=tuple(sp.expand(sum(c*inv.mono(v,e) for e,c in sp.Poly(p,*xs,domain=sp.QQ).terms())) for p in updates[j])
    return v


def batch(m,depth=MAX_DEPTH,cap=MAX_PATHS):
    """Strong comparator: use every symbolic path's exact coefficient constraints."""
    xs,_,init,updates,d=m;es=inv.exponents(len(xs),d)
    maps=list(paths(m,depth,cap));blocks=[block(m,v,es)[1] for _,v in maps]
    mm=sp.Matrix.vstack(*blocks);g=inv.basis(relations(mm.nullspace(),xs,es),xs)
    gens=list(g)
    sound=all(inv.substitution(p,xs,init)==0 for p in gens) and all(
        g.reduce(inv.substitution(p,xs,f))[1]==0 for f in updates for p in gens)
    standard=inv.standard(es,g)
    replayed=[replay_map(m,w) for w,_ in maps]
    if replayed!=[v for _,v in maps]:raise AssertionError('path map replay mismatch')
    cm=sp.Matrix.vstack(*(block(m,v,standard)[1] for v in replayed))
    rank=len(cm.rref()[1]);complete=sound and rank==len(standard)
    return {'certificate':{'sound':sound,'complete':complete,'generators':[str(p) for p in gens],
            'sample_rank':rank,'quotient_monomials':len(standard),
            'bounded_invariant_dimension':len(es)-len(standard) if complete else None},
            'examined_paths':len(maps),'coefficient_entries':mm.rows*mm.cols,
            'certificate_entries':cm.rows*cm.cols,'sample_count':None}


def refute(m,polys,depth=MAX_DEPTH,cap=MAX_PATHS):
    """A failed inductive certificate is not a counterexample. Require reachability."""
    xs,params,_,_,_=m
    for word,values in paths(m,depth,cap):
        for p in polys:
            image=inv.substitution(p,xs,values)
            if image==0:continue
            args=specialize(image,params)
            state=tuple(inv.substitution(v,params,args) for v in values)
            value=inv.substitution(p,xs,state)
            if value==0 or not inv.replay(m,{state:(args,word)}):raise AssertionError('invalid refutation')
            return {'status':'refuted','generator':str(p),'path':list(word),'parameters':list(args),
                    'state':[str(v) for v in state],'value':str(value)}
    return {'status':'unproved','reason':'no reachable counterexample within path bound; not a proof'}


def concrete(m,grid):
    pts=inv.samples(m,steps=MAX_DEPTH,grid=grid);p,stats=inv.discover(m,pts,'dense')
    return {'certificate':inv.verify(m,pts,p),'sample_count':len(pts),'fit_entries':stats['matrix_entries']}


def run(repeats=3):
    data=json.loads(inv.DEVELOPMENT.read_text());out=[]
    for row in data['models']:
        m=inv.model(row);methods={}
        for name,fn in [('grid4',lambda:concrete(m,range(5))),('grid7',lambda:concrete(m,range(8))),('symbolic_batch',lambda:batch(m)),('active',lambda:active(m))]:
            times=[]
            for _ in range(repeats):
                start=process_time();r=fn();times.append(process_time()-start)
            r['cpu_seconds']=times;r['median_cpu_seconds']=median(times);methods[name]=r
        out.append({'id':row['id'],'methods':methods})
    geo=inv.model(data['models'][-1]);bad,_=inv.discover(geo,inv.samples(geo),'dense')
    control=inv.model({'vars':['x','y'],'params':[],'initial':['0','0'],'updates':[['y','y']],'degree':1})
    x=control[0][0];assert not inv.verify(control,inv.samples(control),[x])['sound']
    return {'status':'development_only','models':out,'geo1_refutation':refute(geo,bad),
            'noninductive_true_control':refute(control,[x]),'sympy_version':sp.__version__}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('out',type=Path);p.add_argument('--repeats',type=int,default=3);a=p.parse_args()
    if a.repeats<1:raise ValueError('repeats')
    r=run(a.repeats);a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2)+'\n')
    print(json.dumps({'status':r['status'],'models':[{'id':x['id'],'methods':{k:{'sound':v['certificate']['sound'],'complete':v['certificate']['complete'],'dimension':v['certificate'].get('bounded_invariant_dimension'),'points':v['sample_count'],'paths':v.get('examined_paths'),'cpu':v['median_cpu_seconds']} for k,v in x['methods'].items()}} for x in r['models']], 'geo1_refutation':r['geo1_refutation'],'noninductive_true_control':r['noninductive_true_control']},indent=2))


if __name__=='__main__':main()
