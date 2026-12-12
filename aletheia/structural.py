"""Cumulative term induction and exact, domain-scoped identity audits."""
from itertools import product, combinations
from random import Random
from functools import lru_cache
from .engine import V, BASE, size, subtrees, normalize, compositions, compare


@lru_cache(None)
def context(q, n):
    if not (2 <= q <= 4 and 1 <= n <= 4):
        raise ValueError('unsupported finite algebra')
    rows = tuple(product(range(q), repeat=n))
    return rows, tuple(tuple(r[i] for r in rows) for i in range(n))


def signature(library):
    ops = dict(BASE)
    for i, body in enumerate(library):
        variables = set()
        def check(t):
            if t[0] == 'v':
                if len(t) != 2 or type(t[1]) is not int or t[1] < 0:
                    raise ValueError('bad variable')
                variables.add(t[1])
            else:
                if t[0] not in ops or len(t)-1 != ops[t[0]]:
                    raise ValueError('bad operator, arity or forward reference')
                for a in t[1:]:
                    check(a)
        check(body)
        if not variables or variables != set(range(len(variables))) or len(variables) > 2 or size(body) < 2:
            raise ValueError('bad abstraction parameters')
        ops[f'm{i}'] = len(variables)
    return ops


def evaluate(t, vals, q, library=()):
    op = t[0]
    if op == 'v':
        return vals[t[1]]
    args = tuple(evaluate(a, vals, q, library) for a in t[1:])
    if op == 'not':
        return tuple(q-1-x for x in args[0])
    if op == 'and':
        return tuple(map(min, *args))
    return evaluate(library[int(op[1:])], args, q, library)


def costs(library):
    """Primitive vector applications for a call on already evaluated arguments."""
    c = {'not': 1, 'and': 1}
    def body_cost(t):
        return 0 if t[0] == 'v' else c[t[0]] + sum(map(body_cost, t[1:]))
    for i, body in enumerate(library):
        c[f'm{i}'] = body_cost(body)
    return c


def search(q, n, library=(), bound=9, budget=30000, audit=False):
    if bound < 1 or budget < n:
        raise ValueError('invalid search limits')
    ops, work = signature(library), costs(library)
    _, vals = context(q, n)
    best = {v: V(i) for i,v in enumerate(vals)}
    layers = {1: list(best.items())}
    used, attempts, equations = n, n, set()
    for k in range(2, bound+1):
        layers[k] = []
        for op, arity in ops.items():
            for parts in compositions(k-1, arity):
                for choice in product(*(layers[p] for p in parts)):
                    if used + work[op] > budget:
                        return best, used, attempts, equations
                    used += work[op]
                    attempts += 1
                    args = tuple(v for v,_ in choice)
                    tree = (op, *(t for _,t in choice))
                    if op == 'not':
                        value = tuple(q-1-x for x in args[0])
                    elif op == 'and':
                        value = tuple(map(min, *args))
                    else:
                        value = evaluate(library[int(op[1:])], args, q, library)
                    if value not in best:
                        best[value] = tree
                        layers[k].append((value,tree))
                    elif audit and tree != best[value]:
                        equations.add((best[value], tree))
        if len(best) == q**(q**n) and not audit:
            break
    return best, used, attempts, equations


def proposals(best, targets, library, limit=8):
    support = {}
    for v in targets:
        if v not in best:
            continue
        for t, arity in {normalize(s) for s in subtrees(best[v]) if 3 <= size(s) <= 7}:
            if 1 <= arity <= 2 and t not in library:
                support.setdefault(t,set()).add(v)
    return [(t,len(support[t])) for t in sorted((t for t in support if len(support[t])>=2),
            key=lambda t:(-len(support[t])*(size(t)-1),repr(t)))[:limit]]


def checked(q,n,library,bound,budget,audit=False):
    best, used, attempts, equations = search(q,n,library,bound,budget,audit)
    _, vals = context(q,n)
    if not all(evaluate(t,vals,q,library)==v for v,t in best.items()):
        raise AssertionError('invalid witness')
    return best, used, attempts, equations


def train(batches, bound=9, budget=30000):
    library, rounds, total = (), [], 0
    for batch in batches:
        base, used, _, _ = checked(2,3,library,bound,budget)
        total += used
        key, selected, trials = (0,0), None, []
        for body,support in proposals(base,batch,library):
            augmented = library+(body,)
            found, work, _, _ = checked(2,3,augmented,bound,budget)
            total += work
            m = compare(base,found,batch,size(body))
            rank = (m['candidate_solved']-m['baseline_solved'],m['net_saved_nodes'])
            trials.append({'body':body,'support':support,'work':work,'metrics':m})
            if rank > key:
                key,selected = rank,body
        if selected is not None:
            library += (selected,)
        rounds.append({'targets':[list(x) for x in batch],'base_work':used,
                       'selected':selected,'trials':trials})
    return library, total, rounds


# Known formulas, not asserted laws of arbitrary algebras.
X,Y = V(0),V(1)
NOT = lambda a: ('not',a)
AND = lambda a,b: ('and',a,b)
EXPERT = (NOT(AND(NOT(X),NOT(Y))), NOT(AND(X,NOT(Y))),
          AND(NOT(X),NOT(Y)), NOT(AND(X,Y)),
          AND(('m0',X,Y),('m3',X,Y)), NOT(('m4',X,Y)))


def chain_targets(seed):
    _, vals = context(3,3)
    literals = [*vals,*(tuple(2-x for x in v) for v in vals)]
    clauses = sorted(set(literals)|{tuple(map(min,*c)) for c in combinations(literals,2)})
    functions = sorted({tuple(map(max,*c)) if len(c)>1 else c[0]
                        for k in (1,2,3) for c in combinations(clauses,k)})
    return Random(seed).sample(functions,128)


def audit_identities():
    _,_,_,eqs = checked(2,2,(),7,30000,True)
    rows, vals = context(3,2)
    rejected, retained = [],0
    for a,b in sorted(eqs,key=lambda pair:(size(pair[0])+size(pair[1]),repr(pair))):
        left,right = evaluate(a,vals,3),evaluate(b,vals,3)
        mismatch = next((i for i,(x,y) in enumerate(zip(left,right)) if x!=y),None)
        if mismatch is None:
            retained += 1
        else:
            rejected.append({'lhs':a,'rhs':b,'assignment':rows[mismatch],
                             'lhs_value':left[mismatch],'rhs_value':right[mismatch]})
    return {'boolean_equalities':len(eqs),'chain_equalities':retained,
            'rejected':rejected,'scope':'exact only on these finite algebras; collision sample, not all terms'}


def experiment(seed, bound=9, budget=30000):
    targets = list(product(range(2),repeat=8))
    Random(seed).shuffle(targets)
    library, learning_work, rounds = train([targets[:64],targets[64:128]],bound,budget)
    domains = []
    for q,held in ((2,targets[128:]),(3,chain_targets(seed))):
        direct,dw,da,_ = checked(q,3,(),bound,budget)
        expert,ew,ea,_ = checked(q,3,EXPERT,bound,budget)
        learned,lw,la,_ = checked(q,3,library,bound,budget)
        full_cap = learning_work+budget
        # This is an upper bound on one-shot learning + inference work.
        more_direct,mdw,_,_ = checked(q,3,(),64,full_cap)
        more_expert,mew,_,_ = checked(q,3,EXPERT,64,full_cap)
        # Post-hoc mechanism diagnostics, not used for selection.
        first,fw,_,_ = checked(q,3,library[:1],bound,budget)
        equal_work_direct,edw,_,_ = checked(q,3,(),64,lw)
        domains.append({'q':q,'targets':held,'work':{'direct':dw,'expert':ew,'learned':lw,
                        'direct_full_cap':mdw,'expert_full_cap':mew},
                        'attempts':{'direct':da,'expert':ea,'learned':la},
                        'learned_vs_direct':compare(direct,learned,held,sum(map(size,library))),
                        'expert_vs_direct':compare(direct,expert,held,sum(map(size,EXPERT))),
                        'learned_vs_expert':compare(expert,learned,held,sum(map(size,library))-sum(map(size,EXPERT))),
                        'learned_vs_direct_full_cap':compare(more_direct,learned,held),
                        'learned_vs_expert_full_cap':compare(more_expert,learned,held),
                        'posthoc':{'first_only_work':fw,'equal_work_direct':edw,
                                   'two_vs_first':compare(first,learned,held,sum(map(size,library[1:]))),
                                   'learned_vs_equal_work_direct':compare(equal_work_direct,learned,held)},
                        'learned_witnesses':[{'target':v,'term':learned[v]} for v in held if v in learned]})
    return {'seed':seed,'bound':bound,'budget':budget,'library':library,
            'learning_work':learning_work,'rounds':rounds,'domains':domains}


def run():
    return {'experiments':[experiment(seed) for seed in (0,1,2)],
            'identity_audit':audit_identities(),'status':'finite_tested'}


if __name__ == '__main__':
    import json
    print(json.dumps(run(),indent=2))
