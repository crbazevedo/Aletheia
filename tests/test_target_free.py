import copy
import json
import unittest
from fractions import Fraction as Q
from aletheia import separation as s, target_free as t, joint_information as j

class SeparatorTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.report=t.run()

    def test_generic_projection(self):
        rows=(((1,1),(2,-1)),((2,1),))
        self.assertEqual(s.separate(rows,(),2,[Q(1)])['status'],'extended')
        r=s.separate(rows,(),2,[Q(-1)])
        self.assertEqual(r['status'],'separated')
        self.assertEqual(r['cut'],[[1,1]])
        self.assertTrue(s.verify(rows,(),2,[Q(-1)],r))
        bad=copy.deepcopy(r);bad['certificate'][0][1]='-1'
        with self.assertRaises(ValueError):s.verify(rows,(),2,[Q(-1)],bad)

    def test_saved_controls_without_solver(self):
        si=tuple(sorted(set(j.shannon(5)+j.ingleton())))
        known,_=t.known(si)
        rows=j.shannon(7);eq=tuple(j.requirements(j.A,j.B,j.Z)+j.requirements(j.A,j.C,j.Y))
        data=json.loads((t.ROOT/'research/M10-W-controls.json').read_text())
        bases=json.loads((t.ROOT/'research/M10-V-witnesses.json').read_text())['witnesses']
        for item in data['controls']:
            b=bases[item['base_index']]
            base=[Q(a,b['denominator']) for a in b['base']]
            self.assertTrue(s.verify(rows,eq,127,base,dict(item,status='separated')))
            self.assertTrue(s.verify_implication(tuple(tuple(x) for x in item['cut']),known,item['known_certificate']))

    def test_calibration_and_known_theory(self):
        r=self.report
        self.assertEqual(r['planted_controls'],['separated','separated','extended'])
        self.assertEqual(r['known_rows'],1905)
        self.assertEqual(r['dfz_rows'],1700)
        self.assertEqual(r['distinct_cuts'],r['known_implications'])
        self.assertTrue(r['corruption_rejected'])
        si=tuple(sorted(set(j.shannon(5)+j.ingleton())))
        kr,_=t.known(si)
        for row in r['comparison']:
            self.assertTrue(s.verify_implication(row['cut'],kr,row['known_certificate']))
        self.assertEqual(j.target('18'),j.plus(*(t.parse(x,(1,2,4,8,16)) for x in ' '.join(t.DFZ[17]).split())))
        self.assertEqual(j.target('20'),j.plus(*(t.parse(x,(1,2,4,8,16)) for x in ' '.join(t.DFZ[19]).split())))

if __name__=='__main__':unittest.main()
