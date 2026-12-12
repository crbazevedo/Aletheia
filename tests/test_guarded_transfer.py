import unittest
from aletheia import proof_transfer as b
from aletheia.guarded_transfer import (load,features,fit,schedule,promotion,METHODS,
                                      TRAIN,VOCAB,FEATURES)


class GuardedTests(unittest.TestCase):
    def test_fresh_families_and_no_target_names(self):
        src,held,_=load()
        self.assertEqual(len(src),8);self.assertEqual(len(held),32)
        self.assertFalse({r['family'] for r in src}&{r['family'] for r in held})
        names=[r['upstream_name'] for r in held]
        for r in held:
            t=b.task(r)
            for p in b.PLANS:
                script=b.tactic(p,t,(),VOCAB[t.family])
                self.assertFalse(any(n in script for n in names))

    def test_guard_transfer_uses_structure_not_family_identity(self):
        src,held,_=load()
        rows=[]
        for r in src:
            f=features(b.task(r))
            rows.append({'family':r['family'],'features':f,
                         'outcomes':{p:(p=='cases_one' and not f['recursive']) or
                                     (p=='induct' and f['recursive']) for p in TRAIN}})
        model=fit(rows)
        self.assertTrue(model['cases_one']['guards'])
        self.assertTrue(all(k in FEATURES for g in model['cases_one']['guards'] for k,v in g['literals']))
        t=b.task(held[0])
        plans,g=schedule(model,t,True)
        self.assertEqual(plans[0],'cases_one')
        self.assertIn('cases_one',g)
        self.assertEqual(set(plans),set(b.PLANS))
        with self.assertRaises(ValueError):fit(rows[:-1])

    def test_gate_includes_global_and_training_floor(self):
        def r(s,c,t=0):return {'solved':s,'total':16,'paid_credits':c,'training_credits':t}
        m={k:r(16,16) for k in METHODS};m['learned']=r(16,48,32)
        g=promotion({'Sum':m,'Int':m})
        self.assertFalse(g['passed'])
        self.assertFalse(g['families']['Sum']['cost_gate_feasible_at_floor'])
        self.assertFalse(g['families']['Sum']['coverage_gate_possible_from_ceiling'])
        m={k:r(12,100) for k in METHODS};m['learned']=r(14,100,32)
        self.assertTrue(promotion({'Sum':m,'Int':m})['passed'])
        m['global']=r(14,90,32)
        self.assertFalse(promotion({'Sum':m,'Int':m})['passed'])


if __name__=='__main__':unittest.main()
