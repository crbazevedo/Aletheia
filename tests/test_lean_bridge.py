import copy
import json
import tempfile
import unittest
from pathlib import Path
from aletheia.lean_bridge import theorem, export, audit_output, certify


def fixture(kind='held', hostile=False):
    x=('?' if kind=='schema' else 'v', 'x) := by sorry\naxiom evil : False' if hostile else 'a')
    e=('one',)
    mul=lambda a,b:('mul',a,b)
    proof=((mul(mul(e,x),e),mul(x,e),x),
           (('left_m',(0,),(('x',x),)),('right_m',(),(('x',x),))))
    return json.loads(json.dumps(proof))


def report():
    ex=[]
    for t in ('monoid','semiring'):
        p=fixture();s=fixture('schema')
        ex.append({'theory':t,'libraries':{'lgg':[s]},'library_stats':{'lgg':{'selected':1}},
                   'held':[{'id':str(i),'start':p[0][0],'goal':p[0][-1],
                     'methods':{'lgg':{'proof':p if i==0 else None,'metrics':{'reason':'solved' if i==0 else 'depth'}}}} for i in range(9)],
                   'summary':{'lgg':{'solved':1}}})
    return {'experiments':ex}


class BridgeTests(unittest.TestCase):
    def test_contextual_translation_and_explicit_laws(self):
        s=theorem('m06_test',fixture('schema'),'monoid','schema')
        self.assertIn('law_left_m : ∀ a0 : Carrier, (mul one a0) = a0',s)
        self.assertIn('congrArg (fun hole : Carrier => (mul hole one)) (law_left_m v0)',s)
        self.assertIn('#print axioms m06_test',s)
        self.assertNotIn('axiom ',s)

    def test_hostile_variable_names_are_opaque(self):
        s=theorem('m06_test',fixture(hostile=True),'monoid','held')
        self.assertNotIn('sorry',s);self.assertNotIn('evil',s)
        self.assertEqual(s,theorem('m06_test',fixture(),'monoid','held'))
        with self.assertRaises(ValueError):theorem('m06_test\naxiom evil : False',fixture(),'monoid','held')

    def test_corrupted_proofs_rejected(self):
        for bad in ('rule','path','binding','result','meta'):
            p=fixture()
            if bad=='rule':p[1][0][0]='unknown'
            if bad=='path':p[1][0][1]=[True]
            if bad=='binding':p[1][0][2][0][1]=['v','wrong']
            if bad=='result':p[0][-1]=['one']
            if bad=='meta':p=fixture('schema')
            with self.assertRaises(ValueError):theorem('m06_test',p,'monoid','held')

    def test_exact_axiom_audit(self):
        clean="Proofs.lean:5:0: 'm06_a' does not depend on any axioms\n"
        self.assertTrue(audit_output(0,clean,['m06_a']))
        for rc,log,names in [(1,clean,['m06_a']),(0,clean,['m06_a','m06_b']),(0,clean+clean,['m06_a']),(0,clean,[]),(0,clean+"'m06_b' depends on axioms: [sorryAx]",['m06_a']),(0,clean+'warning: declaration', ['m06_a'])]:
            self.assertFalse(audit_output(rc,log,names))

    def test_preserves_lean_proxy_name(self):
        from unittest.mock import patch
        import subprocess
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            manager=root/'elan'
            manager.write_text('proxy')
            proxy=root/'lean'
            proxy.symlink_to(manager)
            out=root/'out'
            m=export(report(),out)
            with patch('aletheia.lean_bridge.shutil.which',return_value=str(proxy)), patch(
                    'aletheia.lean_bridge.subprocess.run',
                    return_value=subprocess.CompletedProcess([],1,stdout='not Lean')) as runner:
                self.assertEqual(certify(out,m)['status'],'lean_not_verified')
                self.assertEqual(runner.call_args.args[0][0],str(proxy))

    def test_export_and_missing_lean_fail_closed(self):
        with tempfile.TemporaryDirectory() as d:
            m=export(report(),d)
            self.assertEqual(len(m['theorems']),8)
            self.assertEqual(m['status'],'exported_not_verified')
            r=certify(d,m,'__missing_lean_executable__')
            self.assertEqual(r['status'],'lean_not_verified')
            self.assertEqual(json.loads((Path(d)/'verification.json').read_text())['status'],'lean_not_verified')
            p=report();p['experiments'][0]['held'][0]['goal']=['one']
            with self.assertRaises(ValueError):export(p,d)


if __name__=='__main__':unittest.main()
