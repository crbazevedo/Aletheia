import unittest
from aletheia.rectangle_gluing import Quartet, controls, run, BudgetExceeded, union


class RectangleGluingTests(unittest.TestCase):
    def test_registered_corpora(self):
        r=run()
        self.assertEqual(r['status'],'development')
        self.assertEqual(r['binary']['relations'],65535)
        self.assertEqual(r['binary']['raw_positive_checks'],65535)
        self.assertEqual(r['binary']['group_controls'],67)
        self.assertEqual(r['binary']['obstruction_count'],0)
        self.assertEqual(r['expanded']['counts'],{'attainable':889,'obstruction':1,'duplicate':6})
        self.assertEqual(r['expanded']['unresolved'],[])
        self.assertEqual(r['controls'],'passed')

    def test_exact_counterexample(self):
        q=Quartet(2,3);T=65630339003
        a,b,L,R,w,_,_=q.exact_minima(T)
        self.assertEqual((a,b,len(L),len(R),w),(5,4,1,1,None))
        r=q.witness(T,a,b,L,R)
        self.assertEqual([p['sizes'] for p in r['pareto']],[[5,5],[6,4]])
        self.assertEqual(r['incompatible_pairs'][0]['uncovered'],[0,1,12,22,23])
        self.assertEqual(r['all_cover_counts']['left'][5],1)
        self.assertEqual(r['all_cover_counts']['right'][4],1)

    def test_fooling_sets(self):
        from itertools import product
        q=Quartet(2,3);T=65630339003
        for S,points,expected in [(T,[0,9,14,20,33],(3,6,24,32,45)),
                                  (q.transpose(T),[0,7,17,19],(3,5,54,56))]:
            boxes=q.boxes(S)
            options=[tuple(i for i,b in enumerate(boxes) if b>>p&1) for p in points]
            self.assertTrue(all(options))
            self.assertTrue(all(not set(a)&set(b) for i,a in enumerate(options) for b in options[i+1:]))
            survivors=[tuple(sorted(q.supports[i] for i in ids)) for ids in product(*options)
                       if union(boxes[i] for i in ids)==S]
            self.assertEqual(survivors,[expected])

    def test_controls(self):
        self.assertEqual(controls(),'passed')
        q=Quartet(2,2)
        with self.assertRaises(ValueError):q.raw_accept(1,1,1,[(1,0)])
        with self.assertRaises(ValueError):Quartet(3,3)
        with self.assertRaises(ValueError):q.minimum_covers(0)
        with self.assertRaises(BudgetExceeded):q.minimum_dp(1,cap=0)
        self.assertEqual(q.compatible(1,iter([1]),iter([1]))[0],(1,1))
        with self.assertRaises(BudgetExceeded):q.compatible(1,[1],[1],cap=0)

if __name__=='__main__':unittest.main()
