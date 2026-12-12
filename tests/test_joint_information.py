import copy
import unittest
from fractions import Fraction as Q
from aletheia import joint_information as j

class JointInformationTests(unittest.TestCase):
    def test_registered_cones(self):
        self.assertEqual(len(j.pairs()),285)
        self.assertEqual(len(j.shannon(5)),85)
        self.assertEqual(len(j.shannon(7)),679)
        self.assertEqual(len(j.ingleton()),125)
        self.assertEqual(j.system('Pall')[2],9151)

    def test_exact_dual_and_corruption(self):
        for name in j.TARGETS:
            c=j.certificate(name)
            self.assertTrue(j.verify_certificate(name,c))
            bad=copy.deepcopy(c)
            bad['terms'][0][1]=str(Q(bad['terms'][0][1])+1)
            with self.assertRaises(ValueError):j.verify_certificate(name,bad)
            # Remove the full extractability assumptions, not determinism:
            # corrected inequality still has a certificate.
            self.assertTrue(c['determinism'])
            bad=copy.deepcopy(c);bad['determinism']=[]
            with self.assertRaises(ValueError):j.verify_certificate(name,bad)

    def test_primal_and_dual_checker(self):
        r=j.solve('SI','18')
        self.assertEqual(r['status'],'exact_witness')
        self.assertLess(j.verify_primal('SI','18',r['values'],r['denominator']),0)
        self.assertTrue(r['optimum_certified'])
        self.assertEqual(j.verify_dual('SI','18',r),Q(r['value']))
        bad=list(r['values']);bad[-1]+=1
        with self.assertRaises(ValueError):j.verify_primal('SI','18',bad,r['denominator'])

    def test_transfer(self):
        r=j.transfer({n:j.certificate(n) for n in j.TARGETS})
        self.assertEqual(sum(x['models'] for x in r),192)
        self.assertEqual(sum(x['checks'] for x in r),384)

if __name__=='__main__':unittest.main()
