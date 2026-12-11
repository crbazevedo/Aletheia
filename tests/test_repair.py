import unittest
from itertools import combinations
from aletheia.repair import (dataset, synthesize, guard_mask, admissible, rule_mask,
                            measure, pool, chain_cases, ring_cases, ring_model)


class RepairTests(unittest.TestCase):
    def test_exact_conjunction_and_dnf(self):
        d=dataset('toy',[(i,) for i in range(4)],
                  {'a':lambda x:x in (0,1),'b':lambda x:x in (0,2),
                   'c':lambda x:x==3},lambda x:True,lambda x:x in (0,3))
        r=synthesize(d)
        self.assertEqual(set(r['minimal']),{('a','b'),('c',)})
        self.assertEqual(rule_mask(d,r['rules']['dnf']),d.positive)
        self.assertEqual(r['rules']['single'],(('c',),))

    def test_minimality_and_completeness_against_naive(self):
        d=ring_model(6,'mul_cancel')
        r=synthesize(d,True)
        safe=[]
        for k in range(4):
            for c in combinations(sorted(d.atoms),k):
                m=guard_mask(d,c)
                if admissible(d,m,True) and not m&d.negative:
                    safe.append(c)
        expected={c for c in safe if not any(set(b)<set(c) for b in safe)}
        self.assertEqual(set(r['minimal']),expected)

    def test_nonvacuity_and_conclusion_only(self):
        d=dataset('toy',[(i,) for i in range(4)],
                  {'conclusion':lambda x:x==0,'vacuous':lambda x:x==3},
                  lambda x:x<3,lambda x:x==0)
        self.assertEqual(synthesize(d,True)['minimal'],())

    def test_pool_uses_disjoint_offsets(self):
        a=dataset('a',[(0,),(1,)],{'p':lambda x:x==0},lambda x:True,lambda x:x==0)
        b=dataset('b',[(0,),(1,),(2,)],{'p':lambda x:x==2},lambda x:True,lambda x:x==2)
        p=pool([a,b]);self.assertEqual(p.positive.bit_count(),2)
        self.assertEqual(guard_mask(p,('p',)),p.positive)

    def test_chain_transfer(self):
        cases=chain_cases();self.assertEqual(len(cases),75)
        self.assertTrue(all(not h['false_accept'] for c in cases for h in c['methods']['dnf']['held']))
        self.assertTrue(any(sum(h['accepted_positive'] for h in c['methods']['exact']['held'])>
                            sum(h['accepted_positive'] for h in c['methods']['single']['held']) for c in cases))
        self.assertTrue(any(not c['methods']['dnf']['held'][-1]['exact_on_active'] for c in cases))

    def test_ring_transfer_failure_and_abstention(self):
        cs={c['case']:c for c in ring_cases()}
        self.assertEqual(cs['square_zero']['methods']['exact']['rule'],())
        self.assertEqual(cs['mul_cancel']['methods']['exact']['rule'],(('unit(a)',),))
        self.assertEqual(sum(h['false_accept'] for h in cs['square_equality']['methods']['exact']['held']),28)
        self.assertTrue(all(not h['false_accept'] for h in cs['square_equality']['methods']['single']['held']))


if __name__=='__main__':
    unittest.main()
