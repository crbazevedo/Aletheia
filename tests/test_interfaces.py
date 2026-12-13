import unittest
from aletheia import interfaces as i

class InterfaceTests(unittest.TestCase):
    def test_group_realizations(self):
        r=i.run()
        self.assertEqual(len(r['conservation']),24)
        self.assertEqual(r['groups'][0]['codes'],67)
        self.assertGreater(r['groups'][-1]['nonabelian_codes'],0)
        self.assertEqual(r['controls'],'passed')

    def test_trivial_and_invalid(self):
        g=i.cyclic(2);edges=i.tree(4,'cubic');zero=frozenset({(0,)*4})
        net=i.construct(g,4,zero,edges)
        self.assertEqual(net['sizes'][4:],(1,1))
        self.assertTrue(i.evaluator(4,edges,net)((0,)*4))
        self.assertFalse(i.evaluator(4,edges,net)((0,0,0,1)))
        with self.assertRaises(ValueError):i.construct(((0,0),(1,0)),4,zero,edges)

if __name__=='__main__':unittest.main()
