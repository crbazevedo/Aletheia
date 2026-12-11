"""Bounded structural discovery over finite Boolean algebras."""
from itertools import product
from random import Random
from functools import lru_cache

V = lambda i: ('v', i)
BASE = {'not': 1, 'and': 2}


def size(t):
    return 1 if t[0] == 'v' else 1 + sum(map(size, t[1:]))


def subtrees(t):
    yield t
    if t[0] != 'v':
        for x in t[1:]:
            yield from subtrees(x)


def normalize(t):
    """Canonicalize variables in traversal order; preserve repeated variables."""
    seen = {}
    def visit(x):
        if x[0] == 'v':
            return V(seen.setdefault(x[1], len(seen)))
        return (x[0], *(visit(a) for a in x[1:]))
    return visit(t), len(seen)


def evaluate(t, vals, mask, macro=None):
    op = t[0]
    if op == 'v':
        return vals[t[1]]
    args = tuple(evaluate(x, vals, mask, macro) for x in t[1:])
    if op == 'not':
        return mask ^ args[0]
    if op == 'and':
        return args[0] & args[1]
    if op == 'M' and macro is not None:
        return evaluate(macro[0], args, mask)
    raise ValueError(f'unknown operation {op}')


def universe(n):
    if not 1 <= n <= 4:
        raise ValueError('n must be in 1..4')
    rows = list(product((0, 1), repeat=n))
    return tuple(sum(row[i] << j for j, row in enumerate(rows)) for i in range(n)), (1 << len(rows)) - 1


def compositions(total, k):
    if k == 1:
        if total >= 1:
            yield (total,)
        return
    for i in range(1, total-k+2):
        for rest in compositions(total-i, k-1):
            yield (i, *rest)


def search(n, bound, budget, macro=None):
    """Enumerate cheapest representatives; budget counts candidate evaluations."""
    if bound < 1 or budget < n:
        raise ValueError('invalid search bounds')
    vals, mask = universe(n)
    best = {v: V(i) for i, v in enumerate(vals)}
    layers = {1: list(best.items())}
    attempts = n
    ops = dict(BASE)
    if macro:
        ops['M'] = macro[1]
    @lru_cache(None)
    def apply(op, args):
        if op == 'not':
            return mask ^ args[0]
        if op == 'and':
            return args[0] & args[1]
        return evaluate(macro[0], args, mask)
    for cost in range(2, bound+1):
        layers[cost] = []
        for op, arity in ops.items():
            for parts in compositions(cost-1, arity):
                for choice in product(*(layers[p] for p in parts)):
                    if attempts >= budget:
                        return best, attempts
                    attempts += 1
                    value = apply(op, tuple(v for v, _ in choice))
                    if value not in best:
                        tree = (op, *(t for _, t in choice))
                        best[value] = tree
                        layers[cost].append((value, tree))
    return best, attempts


def propose(base, train, limit):
    """Mine normalized subtrees from distinct training solutions only."""
    support = {}
    for target in train:
        if target not in base:
            continue
        patterns = {normalize(t) for t in subtrees(base[target]) if 3 <= size(t) <= 6}
        for pat in patterns:
            if 1 <= pat[1] <= 2:
                support.setdefault(pat, set()).add(target)
    ranked = sorted((p for p in support if len(support[p]) >= 2),
                    key=lambda p: (-len(support[p])*(size(p[0])-1), repr(p)))
    return [(p, len(support[p])) for p in ranked[:limit]]


def compare(base, other, targets, definition_cost=0):
    common = [v for v in targets if v in base and v in other]
    return {'baseline_solved': sum(v in base for v in targets),
            'candidate_solved': sum(v in other for v in targets),
            'gained': sum(v in other and v not in base for v in targets),
            'lost': sum(v in base and v not in other for v in targets),
            'common': len(common),
            'baseline_nodes': sum(size(base[v]) for v in common),
            'candidate_nodes': sum(size(other[v]) for v in common),
            'definition_nodes': definition_cost,
            'net_saved_nodes': sum(size(base[v])-size(other[v]) for v in common)-definition_cost}


def benchmark(seed=0, bound=9, budget=100000, limit=12):
    """Fixed 3-variable truth tables, split before search; no holdout selection."""
    n = 3
    if limit < 1:
        raise ValueError('limit must be positive')
    targets = list(range(256))
    Random(seed).shuffle(targets)
    train, held = targets[:128], targets[128:]
    base, attempts = search(n, bound, budget)
    vals, mask = universe(n)
    assert all(evaluate(t, vals, mask) == v for v,t in base.items())
    candidates = []
    # Null is always available. Rank on training coverage, then paid compression.
    chosen, chosen_map, chosen_attempts = None, base, attempts
    best_key = (0, 0)
    for macro, support in propose(base, train, limit):
        other, work = search(n, bound, budget, macro)
        assert all(evaluate(t, vals, mask, macro) == v for v,t in other.items())
        metrics = compare(base, other, train, size(macro[0]))
        key = (metrics['gained']-metrics['lost'], metrics['net_saved_nodes'])
        candidates.append({'definition': macro, 'support': support, 'train': metrics, 'evaluations': work})
        if key > best_key:
            best_key = key
            chosen, chosen_map, chosen_attempts = macro, other, work
    report = {'seed': seed, 'variables': n, 'bound': bound, 'evaluation_budget_per_search': budget,
              'candidate_limit': limit, 'train_targets': train, 'holdout_targets': held,
              'baseline_evaluations': attempts, 'candidate_evaluations': chosen_attempts,
              'selection_evaluations': sum(c['evaluations'] for c in candidates),
              'candidates': candidates, 'selected': chosen,
              'train': compare(base, chosen_map, train, size(chosen[0]) if chosen else 0),
              'holdout': compare(base, chosen_map, held, size(chosen[0]) if chosen else 0),
              'status': 'finite_tested', 'scope': 'Boolean truth tables on three inputs; no general theorem or independent discovery claim'}
    # Additional diagnostic: give the direct grammar the selected search's
    # actual evaluation count, relaxing the syntax bound. Selection cost is separate.
    matched, matched_attempts = search(n, 64, chosen_attempts)
    report['compute_matched'] = {
        'baseline_evaluations': matched_attempts,
        'max_syntax_nodes': 64,
        'holdout': compare(matched, chosen_map, held, size(chosen[0]) if chosen else 0)}
    report['witnesses'] = {str(v): chosen_map[v] for v in held if v in chosen_map and v not in base}
    return report
