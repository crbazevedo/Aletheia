"""Exact rooted-cycle obstruction certificates for finite bijective constraints."""
from collections import Counter
from itertools import combinations, permutations, product
from random import Random
import json


def meet(masks, q):
    out = (1 << q) - 1
    for m in masks:
        out &= m
    return out


def minimum_core(masks, q):
    """Exact cardinality minimum among the supplied obligations, not edges."""
    masks = tuple(masks)
    if type(q) is not int or q < 1 or any(type(m) is not int or not 0 <= m < (1 << q) for m in masks):
        raise ValueError("invalid fixed-set mask")
    if meet(masks, q):
        return None
    for k in range(1, len(masks) + 1):
        for inds in combinations(range(len(masks)), k):
            if not meet((masks[i] for i in inds), q):
                return inds
    raise AssertionError('missing empty intersection')


def fixed(p):
    return sum(1 << i for i, x in enumerate(p) if i == x)


def inverse(p):
    return tuple(p.index(i) for i in range(len(p)))


def compose(a, b):
    return tuple(a[i] for i in b)


def validate(n, q, edges):
    if type(n) is not int or n < 1 or type(q) is not int or q < 2:
        raise ValueError('invalid domain')
    out = []
    seen = set()
    for u, v, p in edges:
        p = tuple(p)
        if (type(u) is not int or type(v) is not int or not 0 <= u < v < n
                or (u, v) in seen or len(p) != q
                or any(type(a) is not int for a in p) or set(p) != set(range(q))):
            raise ValueError('invalid simple bijective constraint')
        seen.add((u, v))
        out.append((u, v, p))
    return tuple(out)


def walk_fixed(edges, q, root, walk):
    """Replay the raw oriented edges, not the discovery tree maps."""
    if not walk:
        raise ValueError('empty walk')
    at = root
    labels = list(range(q))
    for i, direction in walk:
        if type(i) is not int or not 0 <= i < len(edges) or type(direction) is not int or direction not in (-1, 1):
            raise ValueError('invalid walk step')
        u, v, p = edges[i]
        if direction == -1:
            u, v = v, u
            p = inverse(p)
        if at != u:
            raise ValueError('disconnected walk')
        labels = [p[a] for a in labels]
        at = v
    if at != root:
        raise ValueError('open walk')
    return fixed(labels)


def verify(n, q, edges, result):
    edges = validate(n, q, edges)
    if result['status'] == 'satisfiable':
        x = result['labels']
        if (len(x) != n or any(type(a) is not int or not 0 <= a < q for a in x)
                or any(p[x[u]] != x[v] for u, v, p in edges)):
            raise ValueError('invalid assignment')
    elif result['status'] == 'incompatible':
        root, walks = result['root'], result['walks']
        if (type(root) is not int or not 0 <= root < n or not walks
                or type(result.get('order')) is not int or result['order'] != len(walks)):
            raise ValueError('invalid root or empty certificate')
        masks = [walk_fixed(edges, q, root, w) for w in walks]
        if meet(masks, q):
            raise ValueError('common root state survives')
    else:
        raise ValueError('unknown verdict')
    return True


def solve(n, q, edges):
    edges = validate(n, q, edges)
    adj = [[] for _ in range(n)]
    for i, (u, v, p) in enumerate(edges):
        adj[u].append((v, p, i, 1))
        adj[v].append((u, inverse(p), i, -1))
    maps, paths, roots = {}, {}, {}
    tree = set()
    for root in range(n):
        if root in maps:
            continue
        maps[root], paths[root], roots[root] = tuple(range(q)), (), root
        queue = [root]
        for u in queue:
            for v, p, i, direction in adj[u]:
                if v not in maps:
                    tree.add(i)
                    maps[v] = compose(p, maps[u])
                    paths[v] = paths[u] + ((i, direction),)
                    roots[v] = root
                    queue.append(v)
    obligations = {r: [] for r in set(roots.values())}
    for i, (u, v, p) in enumerate(edges):
        if i in tree:
            continue
        w = paths[u] + ((i, 1),) + tuple((j, -d) for j, d in reversed(paths[v]))
        mask = sum(1 << a for a in range(q) if p[maps[u][a]] == maps[v][a])
        obligations[roots[u]].append((mask, w))
    bad, choice = [], {}
    for root, items in sorted(obligations.items()):
        masks = [m for m, _ in items]
        core = minimum_core(masks, q)
        if core is not None:
            bad.append((len(core), root, [items[i][1] for i in core]))
        else:
            x = meet(masks, q)
            choice[root] = (x & -x).bit_length() - 1
    if bad:
        size, root, walks = min(bad)
        result = {'status': 'incompatible', 'root': root, 'walks': walks, 'order': size}
    else:
        result = {'status': 'satisfiable', 'labels': [maps[v][choice[roots[v]]] for v in range(n)]}
    verify(n, q, edges, result)
    return result


def bouquet(q, maps):
    """Each prescribed permutation is one fundamental cycle's holonomy."""
    edges = []
    identity = tuple(range(q))
    for i, p in enumerate(maps):
        u, v = 2*i+1, 2*i+2
        edges.extend([(0, u, identity), (0, v, identity), (u, v, p)])
    return 1 + 2*len(maps), tuple(edges)


def transposition(q, a, b):
    p = list(range(q))
    p[a], p[b] = p[b], p[a]
    return tuple(p)


def affine_maps(d):
    q = 1 << d
    for cols in product(range(1, q), repeat=d):
        linear = [0]*q
        for x in range(1, q):
            lsb = x & -x
            linear[x] = linear[x ^ lsb] ^ cols[lsb.bit_length()-1]
        if len(set(linear)) != q:
            continue
        for b in range(q):
            yield tuple(x ^ b for x in linear)


def hyperplane_map(d, normal, rhs):
    q = 1 << d
    dot = lambda a: (a & normal).bit_count() % 2
    v = next(v for v in range(1, q) if dot(v) == 0)
    # x -> x + v*(l(x)-b); v in kernel ensures invertibility.
    p = tuple(x ^ (v if dot(x) != rhs else 0) for x in range(q))
    assert len(set(p)) == q
    return p


def affine_sharp(d):
    return [hyperplane_map(d, 1 << i, 0) for i in range(d)] + [hyperplane_map(d, (1 << d)-1, 1)]


def histogram(families, q):
    out = Counter()
    for masks in families:
        core = minimum_core(masks, q)
        direct = any(all(m >> a & 1 for m in masks) for a in range(q))
        assert direct == (core is None)
        if core is None:
            out['feasible'] += 1
        else:
            out[str(len(core))] += 1
            assert not meet((masks[i] for i in core), q)
            for i in core:
                assert meet((masks[j] for j in core if j != i), q)
    return dict(out)


def run():
    perm = []
    for q in (2, 3, 4):
        masks = sorted(set(fixed(p) for p in permutations(range(q))))
        families = [tuple(m for i, m in enumerate(masks) if bits >> i & 1) for bits in range(1 << len(masks))]
        hist = histogram(families, q)
        assert max(int(k) for k in hist if k != 'feasible') == q-1
        perm.append({'q': q, 'distinct_fixed_sets': len(masks), 'families': len(families), 'minimum_order': hist})
    rng = Random(613)
    affine = []
    for d in (2, 3):
        maps = list(affine_maps(d))
        masks = sorted(set(map(fixed, maps)))
        families = [tuple(rng.sample(masks, rng.randint(1, min(8, len(masks))))) for _ in range(128)]
        hist = histogram(families, 1 << d)
        assert all(int(k) <= d+1 for k in hist if k != 'feasible')
        affine.append({'dimension': d, 'maps': len(maps), 'distinct_fixed_sets': len(masks), 'families':128, 'minimum_order':hist})
    sharp = []
    for family, params in [('permutation', range(2,11)), ('affine', range(2,7))]:
        for d in params:
            q = d if family == 'permutation' else 1 << d
            maps = [transposition(q, 0, i) for i in range(1,q)] if family == 'permutation' else affine_sharp(d)
            n, edges = bouquet(q, maps)
            result = solve(n,q,edges)
            expected = q-1 if family == 'permutation' else d+1
            assert result['status']=='incompatible' and result['order']==expected
            # Deleting any one entire non-tree obligation repairs this planted instance.
            for i in range(len(maps)):
                repaired = edges[:3*i+2]+edges[3*i+3:]
                assert solve(n,q,repaired)['status']=='satisfiable'
            sharp.append({'family':family,'parameter':d,'labels':q,'minimum_order':result['order']})
    rng = Random(617)
    graphs = []
    for q in (3,4):
        hist = Counter()
        for _ in range(128):
            edges = [(a,b,tuple(rng.sample(range(q),q))) for a,b in combinations(range(4),2) if rng.randrange(3)]
            truth = any(all(p[x[a]]==x[b] for a,b,p in edges) for x in product(range(q),repeat=4))
            result = solve(4,q,edges)
            assert truth == (result['status']=='satisfiable')
            verify(4,q,edges,result)
            hist['feasible' if truth else str(result['order'])]+=1
        graphs.append({'q':q,'graphs':128,'minimum_order':dict(hist)})
    # Plant a two-cycle S3 obstruction. Each separately satisfiable.
    n,edges=bouquet(3,[transposition(3,0,1),transposition(3,0,2)])
    result=solve(n,3,edges)
    assert result['order']==2
    bad=dict(result,walks=result['walks'][:-1],order=result['order']-1)
    try:verify(n,3,edges,bad)
    except ValueError:pass
    else:raise AssertionError('deleted obligation accepted')
    w=result['walks'][0]
    bad=dict(result,walks=[((w[0][0],-w[0][1]),)+w[1:],*result['walks'][1:]])
    try:verify(n,3,edges,bad)
    except ValueError:pass
    else:raise AssertionError('corrupt direction accepted')
    # Reversing an entire closed walk keeps its fixed set.
    reversed_walk=tuple((i,-d) for i,d in reversed(w))
    assert walk_fixed(edges,3,result['root'],w)==walk_fixed(edges,3,result['root'],reversed_walk)
    return {'permutation_families':perm,'affine_families':affine,'sharp_examples':sharp,'random_graphs':graphs,'corruption_controls':'passed','status':'development'}


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
