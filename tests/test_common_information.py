import unittest
from aletheia import common_information as c


class CommonInformationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.report=c.run()

    def test_local_discovery_and_corruption(self):
        r=self.report['local']
        self.assertEqual(r['alpha'],1)
        self.assertFalse(r['attempts'][0]['found'])
        self.assertEqual(len(r['terms']),4)
        self.assertTrue(c.verify_local(r['alpha'],r['terms']))
        with self.assertRaises(ValueError):c.verify_local(0,r['terms'])
        with self.assertRaises(ValueError):c.verify_local(1,r['terms'][:-1])

    def test_transfer_and_sharpness(self):
        r=self.report
        self.assertEqual(sum(x['counts']['models'] for x in r['families']),1280)
        for x in r['sharpness']:
            self.assertIn([x['k'],1],x['saturating_thresholds'])
        self.assertEqual(r['dfz_control']['gap'],'negative')
        self.assertTrue(r['missing_determinism_rejected'])

    def test_exact_interpretation_controls(self):
        v,_=c.entropy_values([(0,0,0,0),(1,1,1,1)])
        self.assertEqual(v(c.A|c.Z),v(c.A))
        self.assertEqual(c.factor(c.delta(False),v),1)
        f=c.rank_values([[(1,0)],[(1,0)],[],[]],2,2)
        self.assertEqual(f(c.Z),1)
        self.assertEqual(c.additive(c.delta(False),f),0)

    def test_lean_export(self):
        s=c.lean_source(self.report['local'])
        self.assertEqual(s.count('#print axioms '),6)
        self.assertNotIn('sorry',s)


if __name__=='__main__':unittest.main()
