import unittest
from aletheia.proof_transfer import (load_corpus, task, fingerprint, learn, order,
    PLANS, tactic, audit, promotion, METHODS)


class ProofTransferTests(unittest.TestCase):
    def test_external_families_and_no_target_reference(self):
        data,_=load_corpus();rows=data['entries']
        self.assertEqual(len(rows),24)
        self.assertEqual(len({fingerprint(r) for r in rows}),24)
        source=tuple(r['upstream_name'] for r in rows if r['split']=='source')
        targets=[r['upstream_name'] for r in rows if r['split']=='heldout']
        for row in rows:
            for plan in PLANS:
                script=tactic(plan,task(row),source)
                self.assertFalse(any(name in script for name in targets))
                self.assertNotIn('exact?',script)

    def test_role_generalization_and_support(self):
        rows=[{'solved':True,'plan':'cases_one','family':'Bool'},
              {'solved':True,'plan':'cases_one','family':'Option'},
              {'solved':True,'plan':'rfl','family':'Option'},
              {'solved':False,'plan':None,'family':'Bool'}]
        selected,_=learn(rows)
        self.assertEqual(selected,('cases_one',))
        self.assertEqual(order(selected)[0],'cases_one')
        self.assertEqual(set(order(selected)),set(PLANS))

    def test_axiom_audit_fail_closed(self):
        self.assertEqual(audit(0,"'m10_trial' does not depend on any axioms"),[])
        self.assertEqual(audit(0,"'m10_trial' depends on axioms: [propext, Quot.sound]"),['Quot.sound','propext'])
        for code,log in [(1,"'m10_trial' does not depend on any axioms"),
                         (0,"'m10_trial' depends on axioms: [sorryAx]"),
                         (0,"'m10_trial' depends on axioms: [hidden]"),
                         (0,"'other' does not depend on any axioms"),(0,'')]:
            self.assertIsNone(audit(code,log))

    def test_promotion_charges_training_and_uses_best_comparator(self):
        def result(solved,paid):return {'solved':solved,'paid_credits':paid,'total':8}
        m={k:result(8,10) for k in METHODS};m['learned']=result(8,8)
        self.assertTrue(promotion({'List':m,'Nat':m})['passed'])
        bad=dict(m,learned=result(8,9))
        self.assertFalse(promotion({'List':m,'Nat':bad})['passed'])
        lower={k:result(6,10) for k in METHODS};lower['learned']=result(7,40)
        self.assertTrue(promotion({'List':lower,'Nat':lower})['passed'])
        self.assertFalse(promotion({'List':m,'Nat':lower})['passed'])


if __name__=='__main__':unittest.main()
