import copy
import unittest
import sympy as sp
from aletheia.coordinates import (corpus,discover,witness,witness_tables,fit,fresh_stats,
                                  verify_dictionary,queries,normalize_corpus,experiment)


class CoordinateTests(unittest.TestCase):
    def test_exact_reconstruction_and_independence(self):
        for name in ('geometry','symmetric'):
            obs,_=corpus(name)
            found,stats=discover(obs)
            self.assertEqual(len(found['basis']),3)
            self.assertTrue(verify_dictionary(obs,found))
            self.assertGreater(stats['linear_systems'],0)

    def test_dependent_coordinates_rejected(self):
        obs,_=corpus('symmetric')
        self.assertIsNone(witness((2,6),witness_tables(obs)))
        self.assertIsNone(fit(obs,(2,6),3,None,fresh_stats()))

    def test_bad_dictionary_rejected(self):
        obs,_=corpus('geometry')
        found,_=discover(obs)
        bad=dict(found)
        bad['definitions']=(found['definitions'][0]+1,)+found['definitions'][1:]
        with self.assertRaises(ValueError):
            verify_dictionary(obs,bad)
        bad=dict(found);bad['certificate']=dict(found['certificate'],determinant='0')
        with self.assertRaises(ValueError):
            verify_dictionary(obs,bad)

    def test_verifier_refuses_missing_witness_and_primitive_definitions(self):
        x=sp.Symbol('x')
        t0,t1=sp.symbols('t0 t1')
        obs=(sp.Poly(x,x,domain=sp.QQ),sp.Poly(x*x,x,domain=sp.QQ))
        bad={'basis':(0,1),'certificate':None,'definitions':(
            sp.Poly(t0,t0,t1,domain=sp.QQ),sp.Poly(t1,t0,t1,domain=sp.QQ))}
        with self.assertRaises(ValueError):
            verify_dictionary(obs,bad)
        obs,_=corpus('geometry')
        found,_=discover(obs)
        for replacement in (obs[-1], found['definitions'][-1].set_domain(sp.ZZ)):
            bad=dict(found,definitions=found['definitions'][:-1]+(replacement,))
            with self.assertRaises(ValueError):
                verify_dictionary(obs,bad)

    def test_frozen_evaluation_partitions(self):
        for name in ('geometry','symmetric'):
            r=experiment(name)
            self.assertTrue(r['partition_equal'])
            self.assertTrue(r['expert_partition_equal'])
            self.assertGreater(r['direct_metrics']['high_order_pairs'],0)
            self.assertEqual(r['direct_metrics']['equality_pairs'],r['learned_metrics']['equality_pairs'])
            self.assertEqual(r['learned_metrics']['total_slots'],
                             r['learned_metrics']['slots']+r['learned']['dictionary_slots'])
            self.assertEqual(r['gate'],r['net_reduction']>=.2)


if __name__=='__main__':unittest.main()
