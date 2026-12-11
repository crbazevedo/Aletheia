"""Exact small-instance validation of coverage identities; Python 3, no dependencies."""
from itertools import product
from fractions import Fraction as F
import json

N = 3
subsets = range(1 << N)
triples = [(a,b,i) for a in subsets for b in subsets for i in range(N)
           if a & b == a and not b & (1 << i)]

def event_union(events, selection):
    result = 0
    for i, ev in enumerate(events):
        if selection & (1 << i):
            result |= ev
    return result

checks = 0
for events in product(range(8), repeat=N):  # all 3-event systems on 3 equiprobable atoms
    values = [F(event_union(events, s).bit_count(), 3) for s in subsets]
    for a,b,i in triples:
        bit = 1 << i
        da, db = values[a|bit]-values[a], values[b|bit]-values[b]
        assert da >= db >= 0
        assert da == F((events[i] & ~event_union(events,a)).bit_count(),3)
        checks += 1

# Hypervolume in unit square, grid coordinates 0, 1/2, 1.
# Baseline: exact inclusion-exclusion rectangle area; candidate: uniform aspiration cells.
from itertools import combinations
points = list(product(range(3), repeat=2))
def hv_direct(pts):
    total = F(0)
    for k in range(1,len(pts)+1):
        for comb in combinations(pts,k):
            total += (-1)**(k+1)*F(min(x for x,y in comb)*min(y for x,y in comb),4)
    return total

def hv_coverage(pts):
    return F(sum(any(x>=a and y>=b for x,y in pts)
                 for a,b in product((1,2), repeat=2)),4)

hv_checks = 0
for scenario_points in product(points, repeat=4):  # 2 alternatives x 2 equiprobable scenarios
    scenarios = [scenario_points[:2], scenario_points[2:]]
    for s in range(4):
        selections = [[p for i,p in enumerate(row) if s & (1<<i)] for row in scenarios]
        expected_hv = sum((hv_direct(p) for p in selections),F(0))/2
        coverage_probability = sum((hv_coverage(p) for p in selections),F(0))/2
        assert expected_hv == coverage_probability
        hv_checks += 1

# Adaptive counterexample: the two success indicators are anticorrelated.
worlds = [(1,0),(0,1)]
prior = F(sum(b for a,b in worlds),len(worlds))
failed_a = [b for a,b in worlds if a == 0]
posterior = F(sum(failed_a),len(failed_a))
assert prior == F(1,2) and posterior == 1 and posterior > prior

# One-step characterization of adaptive submodularity for binary single-target success.
# Given all failures in S, compare the next marginal after observing failure of c.
condition_checks = 0
negative_covariance = 0
for events in product(range(8), repeat=N):
    for S in subsets:
        fail = 7 & ~event_union(events,S)
        if not fail:
            continue
        den = fail.bit_count()
        for b in range(N):
            for c in range(N):
                if b == c or S & ((1 << b) | (1 << c)):
                    continue
                remaining = fail & ~events[c]
                if not remaining:
                    continue
                p = F((events[b] & fail).bit_count(),den)
                q = F((events[c] & fail).bit_count(),den)
                r = F((events[b] & events[c] & fail).bit_count(),den)
                post = F((events[b] & remaining).bit_count(),remaining.bit_count())
                assert post - p == (p*q-r)/(1-q)
                assert (post <= p) == (r >= p*q)
                condition_checks += 1
                negative_covariance += r < p*q

result = {
    'coverage_systems': 8**3,
    'monotonicity_submodularity_marginal_checks': checks,
    'joint_hypervolume_scenario_systems': len(points)**4,
    'expected_hypervolume_identity_checks': hv_checks,
    'conditional_covariance_checks': condition_checks,
    'conditional_negative_covariance_cases': negative_covariance,
    'adaptive_counterexample': {'prior_marginal_B': str(prior), 'conditional_on_A_failure': str(posterior)},
    'status': 'all exact finite checks passed',
    'scope': 'illustrative finite tests; not general proof or blind benchmark'
}
print(json.dumps(result,indent=2))
