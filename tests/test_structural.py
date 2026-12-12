import unittest
from itertools import product
from aletheia.structural import (V, context, signature, costs, evaluate, search,
                                 train, chain_targets, audit_identities, experiment, EXPERT)


class StructuralTests(unittest.TestCase):
    def test_composition_and_cost(self):
        self.assertEqual(signature(EXPERT)['m5'], 2)
        self.assertEqual(costs(EXPERT)['m4'], 7)
        rows, vals = context(2,2)
        self.assertEqual(evaluate(('m4',V(0),V(1)),vals,2,EXPERT),tuple(x^y for x,y in rows))
        self.assertEqual(evaluate(('m5',V(0),V(1)),vals,2,EXPERT),tuple(int(x==y) for x,y in rows))

    def test_filter_support_before_proposal_cap(self):
        from aletheia.structural import proposals
        x,y=V(0),V(1)
        a=('and',x,y)
        b=('not',a)
        c=('not',('and',('not',x),('not',y)))
        self.assertEqual(proposals({0:a,1:b,2:c},[0,1,2],(),limit=1),[(a,2)])

    def test_invalid_library(self):
        for bad in [(('m0',V(0)),), (('and',V(0)),), (('not',V(1)),), (V(0),)]:
            with self.assertRaises(ValueError):
                signature(bad)

    def test_budget_and_exact_semantics(self):
        for q in (2,3):
            best, work, _, _ = search(q,2,EXPERT,9,60)
            self.assertLessEqual(work,60)
            _, vals = context(q,2)
            self.assertTrue(all(evaluate(t,vals,q,EXPERT)==v for v,t in best.items()))

    def test_chain_target_family(self):
        ts = chain_targets(0)
        self.assertEqual(len(set(ts)),128)
        self.assertEqual(ts,chain_targets(0))
        self.assertTrue(all(len(v)==27 and set(v)<=set(range(3)) for v in ts))

    def test_scoped_identity_audit(self):
        r = audit_identities()
        self.assertEqual(r['boolean_equalities'],r['chain_equalities']+len(r['rejected']))
        self.assertGreater(len(r['rejected']),0)
        for w in r['rejected']:
            _, vals = context(2,2)
            self.assertEqual(evaluate(w['lhs'],vals,2),evaluate(w['rhs'],vals,2))
            args = tuple((x,) for x in w['assignment'])
            self.assertNotEqual(evaluate(w['lhs'],args,3),evaluate(w['rhs'],args,3))

    def test_train_scope_and_cumulative_witnesses(self):
        r = experiment(0)
        self.assertEqual(len(r['library']),2)
        trainsets = [set(map(tuple,row['targets'])) for row in r['rounds']]
        self.assertEqual(len(trainsets[0]&trainsets[1]),0)
        self.assertFalse(set(r['domains'][0]['targets']) & set.union(*trainsets))
        for d in r['domains']:
            _, vals = context(d['q'],3)
            self.assertEqual(len(d['learned_witnesses']),d['learned_vs_direct']['candidate_solved'])
            for w in d['learned_witnesses']:
                self.assertEqual(evaluate(w['term'],vals,d['q'],r['library']),w['target'])


if __name__ == '__main__':
    unittest.main()
