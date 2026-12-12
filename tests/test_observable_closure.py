import copy
import json
import unittest
import sympy as sp
from aletheia import invariant_ideals as inv
from aletheia import observable_closure as oc


class ObservableClosureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.models={r['id']:inv.model(r) for r in json.loads(oc.DEVELOPMENT.read_text())['models']}

    def test_sparse_span_coordinates(self):
        s=oc.Span(3)
        self.assertTrue(s.add({1:2,2:3},'a'))
        self.assertTrue(s.add({0:3,2:1},'b'))
        self.assertFalse(s.add({0:6,1:2,2:5},'c'))
        self.assertEqual(s.coords({0:6,1:2,2:5}),{0:1,1:2})
        with self.assertRaises(ValueError):s.coords({2:1})

    def test_registered_exact_representations(self):
        expected={'ps3':(16,10,10,1),'ps5':(57,26,26,1),'egcd':(45,40,40,5),'lcm2':(28,27,27,1)}
        for name,m in self.models.items():
            with self.subTest(name=name):
                d=oc.construct(m,'demand');a=oc.construct(m,'ambient');s=oc.construct(m,'support')
                self.assertEqual((d['P'].rows,d['R'].cols,d['Q'].rows,oc.relations(d).rows),expected[name])
                for z in (a,s,d):
                    self.assertTrue(oc.verify(m,z))
                    self.assertEqual(oc.relations(z),oc.relations(d))
                    self.assertEqual(z['Q'].rows,d['Q'].rows)
                    self.assertGreater(oc.predict(m,z)['output_checks'],0)

    def test_reachable_but_unobservable_directions(self):
        m=inv.model({'vars':['x','y','z'],'params':['u','v','t'],
                     'initial':['u','v','t'],'updates':[['(y+z)**2','y','z']],'degree':1})
        for method in ('ambient','support','demand'):
            z=oc.construct(m,method)
            self.assertTrue(oc.verify(m,z))
            self.assertEqual(z['R'].cols,5 if method=='demand' else 7)
            self.assertEqual(z['Q'].rows,5)
            self.assertGreater(oc.predict(m,z)['output_checks'],0)

    def test_corrupted_certificate(self):
        m=self.models['ps3'];z=oc.construct(m,'demand')
        for key in ('A','Amin','R','Q','B0','Cmin'):
            bad=copy.deepcopy(z)
            a=bad[key][0] if key in ('A','Amin') else bad[key]
            a[0,0]+=1
            with self.subTest(key=key),self.assertRaises(ValueError):oc.verify(m,bad)
        for key in ('P_labels','R_labels','Q_labels'):
            bad=copy.deepcopy(z);bad[key]=bad[key][:-1]
            with self.subTest(key=key),self.assertRaises(ValueError):oc.verify(m,bad)

    def test_abstention_not_impossibility(self):
        m=inv.model({'vars':['x'],'params':['u'],'initial':['u'],'updates':[['x**2']],'degree':1})
        self.assertEqual(oc.construct(m,'demand')['status'],'abstained')
        with self.assertRaises(ValueError):oc.construct(m,'invented')


if __name__=='__main__':unittest.main()
