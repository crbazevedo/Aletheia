import json
import unittest
import sympy as sp
from aletheia import invariant_ideals as inv
from aletheia import obligation_completion as oc


class ObligationCompletionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.models={r['id']:inv.model(r) for r in json.loads(inv.DEVELOPMENT.read_text())['models']}

    def test_exact_active_and_batch_agreement(self):
        for name,dim,rank in [('sqrt1',26,9),('cohencu',57,13),('geo1',10,25)]:
            with self.subTest(name=name):
                m=self.models[name];a=oc.active(m);b=oc.batch(m)
                self.assertTrue(a['certificate']['sound'] and a['certificate']['complete'])
                self.assertTrue(b['certificate']['sound'] and b['certificate']['complete'])
                self.assertEqual(a['certificate']['generators'],b['certificate']['generators'])
                self.assertEqual(a['certificate']['bounded_invariant_dimension'],dim)
                self.assertEqual(a['sample_count'],rank)
                pts={tuple(sp.Rational(v) for v in row['state']):(tuple(row['parameters']),tuple(row['path'])) for row in a['witnesses']}
                self.assertTrue(inv.replay(m,pts))

    def test_real_counterexample_to_sample_alias(self):
        m=self.models['geo1'];bad,_=inv.discover(m,inv.samples(m),'dense')
        self.assertFalse(inv.verify(m,inv.samples(m),bad)['sound'])
        r=oc.refute(m,bad)
        self.assertEqual(r['status'],'refuted')
        self.assertEqual(r['parameters'],[5])
        self.assertEqual(r['state'],['6','25','5'])
        self.assertNotEqual(r['value'],'0')

    def test_noninductive_is_not_false(self):
        m=inv.model({'vars':['x','y'],'params':[],'initial':['0','0'],'updates':[['y','y']],'degree':1})
        x,y=m[0]
        self.assertFalse(inv.verify(m,inv.samples(m),[x])['sound'])
        self.assertEqual(oc.refute(m,[x])['status'],'unproved')
        self.assertTrue(inv.verify(m,inv.samples(m),[x,y])['complete'])

    def test_multivariate_specialization_and_bounded_paths(self):
        x,y=sp.symbols('x y');p=x*(x-1)*y*(y-1)
        values=oc.specialize(p,(x,y))
        self.assertNotEqual(p.subs(dict(zip((x,y),values))),0)
        with self.assertRaises(ValueError):oc.specialize(sp.Integer(0),(x,))
        m=inv.model({'vars':['x'],'params':[],'initial':['0'],'updates':[['x+1'],['x-1']],'degree':2})
        a=oc.active(m,depth=0,cap=1)
        self.assertFalse(a['certificate']['complete'])
        a=oc.active(m,depth=2,cap=5)
        self.assertTrue(a['certificate']['complete'])
        self.assertEqual(a['certificate']['generators'],[])
        self.assertEqual(a['sample_count'],3)


if __name__=='__main__':unittest.main()
