import unittest
from aletheia import interface_lattice as i


class InterfaceLatticeTests(unittest.TestCase):
    def test_registered_corpora(self):
        r=i.run()
        self.assertEqual(sum(x['counts']['families'] for x in r['families']),32906)
        self.assertEqual(sum(x['counts'].get('nondistributive',0) for x in r['families']),26180)
        self.assertEqual(sum(x['counts'].get('distributive_not_ambient_meet_closed',0) for x in r['families']),562)
        c=r['triples_3x3']['counts']
        self.assertEqual(c['locally_exact_triples'],1232381)
        self.assertEqual(c['joint_inexact'],4416)
        self.assertEqual(c['both_nondistributive_joint_exact'],107312)
        self.assertEqual(r['m11a']['missing'],[0,1,12,22,23])
        self.assertEqual(r['controls'],'passed')

    def test_exact_witnesses(self):
        F=(3,5,6);n,G,T=i.incidence(3,F)
        self.assertTrue(i.locally_exact(3,n,F,G,T))
        self.assertEqual(i.safe_join(3,n,F,G,T),0)
        self.assertTrue(i.verify(3,F,i.certificate(3,F)))
        F=(3,6);n,G,T=i.incidence(3,F)
        self.assertEqual(i.safe_join(3,n,F,G,T),T)
        self.assertEqual(i.laws(i.generated(F)),(True,False))
        self.assertTrue(i.verify(3,F,i.certificate(3,F)))

    def test_controls(self):
        self.assertEqual(i.controls(),'passed')
        self.assertTrue(i.verify(3,iter((3,6)),i.certificate(3,(3,6))))
        with self.assertRaises(ValueError):i.safe_join(3,3,(3,),(),1<<9)
        with self.assertRaises(ValueError):i.verify(3,(3,6),{'status':'universal','markers':[]})
        with self.assertRaises(ValueError):i.verify(3,(3,6),{'status':'universal','markers':[[3,0],[3,0],[6,2]]})

if __name__=='__main__':unittest.main()
