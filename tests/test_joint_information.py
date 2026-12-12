import base64
import copy
import json
from pathlib import Path
import zlib
import unittest
from fractions import Fraction as Q
from aletheia import joint_information as j

class JointInformationTests(unittest.TestCase):
    def test_registered_cones(self):
        self.assertEqual(len(j.pairs()),285)
        self.assertEqual(len(j.shannon(5)),85)
        self.assertEqual(len(j.shannon(7)),679)
        self.assertEqual(len(j.ingleton()),120)
        self.assertEqual(j.system('Pall')[2],9151)

    def test_exact_dual_and_corruption(self):
        for name in j.TARGETS:
            c=j.certificate(name)
            self.assertTrue(j.verify_certificate(name,c))
            bad=copy.deepcopy(c)
            bad['terms'][0][1]=str(Q(bad['terms'][0][1])+1)
            with self.assertRaises(ValueError):j.verify_certificate(name,bad)
            # Remove the full extractability assumptions, not determinism:
            # corrected inequality still has a certificate.
            self.assertTrue(c['determinism'])
            bad=copy.deepcopy(c);bad['determinism']=[]
            with self.assertRaises(ValueError):j.verify_certificate(name,bad)

    def test_primal_and_dual_checker(self):
        r=j.solve('SI','18')
        self.assertEqual(r['status'],'exact_witness')
        self.assertLess(j.verify_primal('SI','18',r['values'],r['denominator']),0)
        self.assertTrue(r['optimum_certified'])
        self.assertEqual(j.verify_dual('SI','18',r),Q(r['value']))
        bad=list(r['values']);bad[-1]+=1
        with self.assertRaises(ValueError):j.verify_primal('SI','18',bad,r['denominator'])

    def test_missing_determinism_counterexample(self):
        # A,...,E constant, Z=Y a fair bit. Raw corrected gap is -2 bits.
        values=[Q(4) if m&(j.Z|j.Y) else Q(1) for m in range(1,128)]
        for n in j.TARGETS:
            self.assertLess(j.exp_dot(j.target(n,True),values),1)

    def test_archived_witnesses_without_lp(self):
        path=Path(__file__).resolve().parents[1]/'research/M10-V-witnesses.json'
        data=json.loads(path.read_text())
        self.assertEqual(sorted(x['target'] for x in data['witnesses']),list(j.TARGETS))
        self.assertEqual(sorted(data['certificates']),list(j.TARGETS))
        for w in data['witnesses']:
            raw=zlib.decompress(base64.b64decode(w['extensions'],validate=True))
            self.assertEqual(len(raw),32*len(j.pairs()))
            self.assertTrue(all(48<=d<=57 for d in raw))
            values=w['base']+[d-48 for d in raw]
            actual=j.verify_primal('Pall',w['target'],values,w['denominator'])
            self.assertEqual(actual,Q(w['value']))
            self.assertLess(actual,0)
            self.assertTrue(j.verify_certificate(w['target'],data['certificates'][w['target']]))

    def test_unresolved_optimum_fails_closed(self):
        from unittest.mock import patch
        certs={n:j.certificate(n) for n in j.TARGETS}
        with patch.object(j,'certificate',side_effect=lambda n:certs[n]), patch.object(
                j,'solve',return_value={'status':'unresolved','reason':'test timeout'}), patch.object(j,'transfer',return_value=[]):
            self.assertEqual(j.run()['status'],'unresolved')

    def test_cli_output_directory_and_fail_closed(self):
        from unittest.mock import patch
        from tempfile import TemporaryDirectory
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            out=root/'report.json';lean=root/'new'/'out.lean'
            with patch.object(j,'run',return_value={'status':'development','certificates':{}}), patch.object(j,'lean_source',return_value='test'), patch('sys.argv',['test',str(out),'--lean-out',str(lean)]):
                j.main()
            self.assertEqual(lean.read_text(),'test')
            lean.unlink()
            with patch.object(j,'run',return_value={'status':'unresolved'}), patch('sys.argv',['test',str(out),'--lean-out',str(lean)]):
                with self.assertRaises(SystemExit) as e:j.main()
                self.assertEqual(e.exception.code,1)
            self.assertEqual(json.loads(out.read_text())['status'],'unresolved')
            self.assertFalse(lean.exists())

    def test_transfer(self):
        r=j.transfer({n:j.certificate(n) for n in j.TARGETS})
        self.assertEqual(sum(x['models'] for x in r),192)
        self.assertEqual(sum(x['checks'] for x in r),384)

if __name__=='__main__':unittest.main()
