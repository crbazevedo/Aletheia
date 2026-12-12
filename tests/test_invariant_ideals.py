import json
import unittest

import sympy as sp
from aletheia.invariant_ideals import (
    DEVELOPMENT, parse, model, samples, verify, discover, guided, check_queries,
)


class InvariantIdealTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = {r['id']: r for r in json.loads(DEVELOPMENT.read_text())['models']}

    def test_exact_complete_ideals(self):
        for name, expected in [('sqrt1',26), ('cohencu',57), ('geo1',10)]:
            with self.subTest(name=name):
                m=model(self.rows[name]); pts=samples(m,grid=range(8))
                dense,_=discover(m,pts,'dense')
                p,_,c=guided(m,pts)
                self.assertTrue(c['sound'] and c['complete'])
                self.assertEqual(c['bounded_invariant_dimension'],expected)
                self.assertEqual(verify(m,pts,dense)['generators'],c['generators'])
                self.assertEqual([str(x) for x in p],c['generators'])

    def test_failed_extension_preserves_sound_partial(self):
        m=model(self.rows['geo1']);pts=samples(m)
        dense,_=discover(m,pts,'dense')
        self.assertFalse(verify(m,pts,dense)['sound'])
        p,stats,c=guided(m,pts)
        self.assertTrue(c['sound']);self.assertFalse(c['complete'])
        self.assertEqual(stats['returned_degree'],2)
        self.assertTrue(any(not a['sound'] for a in stats['certificate_attempts']))
        self.assertEqual([str(x) for x in p],['x*z - x - y + 1'])
        self.assertTrue(check_queries(m,pts,['x*z-x-y+1'])['verified'][0]['verified'])

    def test_negative_controls(self):
        m=model(self.rows['sqrt1']);pts=samples(m)
        p,_=discover(m,pts,'dense')
        self.assertFalse(verify(m,pts,[sp.Integer(1)])['sound'])
        self.assertFalse(verify(m,dict(list(pts.items())[:1]),p)['complete'])
        bad=dict(pts);state=next(iter(bad));args,path=bad[state]
        bad[state]=(args,(*path,99))
        self.assertFalse(verify(m,bad,p)['sound'])
        with self.assertRaises(ValueError):parse('f(1)',{})

    def test_post_discovery_consequences(self):
        qs=json.loads((DEVELOPMENT.parent/'consequences.json').read_text())
        for name,queries in qs.items():
            m=model(self.rows[name]);pts=samples(m,grid=range(8))
            c=check_queries(m,pts,queries+['1'])
            self.assertTrue(all(q['verified'] for q in c['verified'][:-1]))
            self.assertFalse(c['verified'][-1]['verified'])


if __name__=='__main__':unittest.main()
