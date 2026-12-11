import unittest
from itertools import product
from aletheia.factor import (Algebra, congruences, discover, verify, lattice, ring,
                             frozen_rules, lattice_benchmark, ring_benchmark, run)


def partitions(n):
    def extend(p):
        if len(p)==n:
            yield p
        else:
            for i in range(max(p,default=-1)+2):
                yield from extend(p+(i,))
    return extend(())


def brute_congruences(a):
    out=set()
    for p in partitions(a.n):
        valid=True
        for name,(arity,_) in a.ops.items():
            images={}
            for row in product(range(a.n),repeat=arity):
                key=tuple(p[i] for i in row)
                value=p[a.call(name,*row)]
                if images.setdefault(key,value)!=value:
                    valid=False; break
            if not valid: break
        if valid: out.add(p)
    return out


class FactorTests(unittest.TestCase):
    def test_congruence_completeness_against_independent_enumerator(self):
        for a in (lattice((2,2),17)[0],lattice((5,),17)[0],ring(6,17)[0]):
            found,complete,_=congruences(a)
            self.assertTrue(complete)
            self.assertEqual(set(found),brute_congruences(a))

    def test_generic_opaque_algebra(self):
        # An arbitrary unary algebra with two independent 2-cycles encoded by a single flip.
        # Do not assume lattice or ring signatures in the discovery engine.
        a=Algebra(4,{'f':(1,(1,0,3,2))})
        factors,maps,log=discover(a)
        self.assertEqual(sorted(f.n for f in factors),[2,2])
        self.assertGreater(verify(a,factors,maps),0)

    def test_cap_is_not_indeccomposability(self):
        a=lattice((2,2),17)[0]
        fs,maps,log=discover(a,cap=1)
        self.assertFalse(log[0]['complete'])
        self.assertEqual(len(fs),1)
        verify(a,fs,maps)

    def test_verifier_rejects_nonbijective_and_nonhomomorphic_maps(self):
        a=ring(6,17)[0]
        fs,maps,_=discover(a)
        with self.assertRaises(ValueError):
            verify(a,fs,((0,)*a.n,)+maps[1:])
        # Relabel a factor projection without changing its operation table.
        permuted=tuple((x+1)%fs[0].n for x in maps[0])
        with self.assertRaises(ValueError):
            verify(a,fs,(permuted,)+maps[1:])
        bad=Algebra(2,{'neg':(1,(0,2))})
        with self.assertRaises(ValueError):
            bad.validate()

    def test_relabeling_invariance(self):
        for seed in (0,1,17,99):
            a=lattice((2,3,4),seed)[0]
            fs,maps,log=discover(a)
            self.assertEqual(sorted(f.n for f in fs),[2,3,4])
            self.assertTrue(all(x['complete'] for x in log))
            self.assertGreater(verify(a,fs,maps),0)

    def test_registered_benchmarks(self):
        r=run()
        self.assertEqual(len(r['lattices']),8)
        self.assertEqual(len(r['rings']),9)
        for row in r['lattices']+r['rings']:
            self.assertEqual(row['factor_sizes'],row['expected_factor_sizes'])
            self.assertEqual(row['oracle_disagreement'],0)
        for row in r['lattices']:
            self.assertEqual(row['summary']['local']['false_accept'],0)
            self.assertEqual(row['summary']['local']['missed_positive'],0)
        self.assertGreater(sum(row['summary']['global']['missed_positive'] for row in r['lattices'][1:]),0)
        for row in r['rings']:
            self.assertEqual(row['premise_disagreement'],0)
            self.assertEqual(row['shared']['false_accept'],0)
            self.assertEqual(row['shared']['missed_positive'],0)
            self.assertEqual(row['reduced_direct'],row['reduced_factors'])
        self.assertGreater(sum(row['naive']['false_accept'] for row in r['rings']),0)


if __name__=='__main__':
    unittest.main()
