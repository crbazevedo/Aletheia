import copy
import unittest
from aletheia import theory_transport as t


class TheoryTransportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r=t.run()

    def test_discovered_equivalence(self):
        r=self.r['learned'];g=r['guard']
        self.assertEqual(g,('cd','dc'))
        self.assertEqual(r['source_pairs'],129)
        self.assertTrue(t.check(*t.GOAL,g,r['sufficiency']))
        self.assertTrue(t.check(*g,t.GOAL,r['necessity']))
        self.assertEqual(len(r['empirical_equivalents']),3)
        self.assertIsNone(t.prove(*t.GOAL,('','')))

    def test_transport_and_strict_witnesses(self):
        self.assertTrue(self.r['scoped_gate'])
        self.assertEqual(sum(x['pairs'] for x in self.r['models']),5206)
        self.assertEqual(sum(x['metrics']['commutation']['fn'] for x in self.r['models']),576)
        for row in self.r['models']:
            self.assertEqual(row['metrics']['learned'],row['metrics']['expert'])
            self.assertEqual(row['metrics']['learned']['fp']+row['metrics']['learned']['fn'],0)
            self.assertEqual(row['consequences']['consequence_errors'],0)
            self.assertIsNotNone(row['strict_witness'])

    def test_invalid_trace_and_map(self):
        r=self.r['learned'];bad=copy.deepcopy(r['sufficiency'])
        bad[0]=(bad[0][0],'dc',bad[0][2])
        with self.assertRaises(ValueError):t.check(*t.GOAL,r['guard'],bad)
        le=((True,True,True),(False,True,True),(False,False,True))
        with self.assertRaises(ValueError):t.validate_closure((1,2,2),le)

    def test_lean_generation(self):
        s=t.lean_source(self.r['learned'])
        self.assertIn('theorem m10t_discovered',s)
        self.assertIn('#print axioms m10t_discovered',s)
        self.assertNotIn('sorry',s)
        bad=copy.deepcopy(self.r['learned']);bad['necessity']=[]
        with self.assertRaises(ValueError):t.lean_source(bad)


if __name__=='__main__':unittest.main()
