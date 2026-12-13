import unittest
from fractions import Fraction as Q
from aletheia.weighted_interfaces import run, retention, tropical, deficit, verify

class WeightedInterfaces(unittest.TestCase):
    def test_registered(self):
        r=run();self.assertEqual(r['nonnegative']['cases'],145);self.assertEqual(r['tropical']['cases'],81);self.assertEqual(r['controls'],'passed')
        self.assertEqual(len(r['chains']),8)

    def test_zero_and_witness(self):
        self.assertEqual(retention([[0,0],[0,0]])[0],1)
        self.assertEqual(retention([[1,1],[0,1]])[0],Q(1,2))
        A=[[0,0],[None,0]];self.assertEqual(deficit(A,tropical(A)[1]),0)

    def test_posthoc_tropical_negative_controls(self):
        A=[[0,0,1],[0,1,1],[1,1,0]]
        self.assertEqual(deficit(A,tropical(A)[1]),1)
        A=[[0,0,None],[0,None,0],[None,0,0]]
        self.assertIsNone(deficit(A,tropical(A)[1]))
        with self.assertRaises(ValueError):retention([[1,-1]])
        with self.assertRaises(ValueError):tropical([[0,0.1]])
        z,H,x,y=retention([[1,1],[0,1]])
        with self.assertRaises(ValueError):verify([[1,1],[0,1]],list(map(float,x)),y)
