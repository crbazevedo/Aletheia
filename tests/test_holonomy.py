import unittest
from aletheia import holonomy as h

class HolonomyTests(unittest.TestCase):
    def test_registered_experiment(self):
        r=h.run()
        self.assertEqual(sum(x['families'] for x in r['permutation_families']),4132)
        self.assertEqual(sum(x['families'] for x in r['affine_families']),256)
        self.assertEqual(len(r['sharp_examples']),14)
        self.assertEqual(sum(x['graphs'] for x in r['random_graphs']),256)
        self.assertEqual(r['corruption_controls'],'passed')

    def test_scope_and_disconnected(self):
        n,edges=h.bouquet(3,[h.transposition(3,0,1),h.transposition(3,0,2)])
        r=h.solve(n+2,3,edges)
        self.assertEqual(r['order'],2)
        self.assertTrue(h.verify(n+2,3,iter(edges),r))
        with self.assertRaises(ValueError):h.verify(n+2,3,edges,dict(r,order=1))
        self.assertEqual(h.minimum_core(iter([2,4]),3),(0,1))
        with self.assertRaises(ValueError):h.minimum_core([8],3)
        self.assertEqual(h.solve(2,3,[])['labels'],[0,0])
        with self.assertRaises(ValueError):h.solve(2,3,[(0,1,(0,0,1))])

if __name__=='__main__':unittest.main()
