import unittest
from experiments.adaptive import Audit, run


class AdaptiveTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = run()

    def test_signed_sum_selection(self):
        self.assertEqual(self.report['selected_coefficients'],[(1,-1)])
        self.assertEqual(sum(x['errors']==0 for x in self.report['candidate_signed_sums']),1)

    def test_exact_validation(self):
        for mode,c in self.report['counts'].items():
            if mode.startswith('posthoc'):
                continue
            self.assertEqual(c['branches'],c['increase']+c['decrease']+c['tie'])
            self.assertEqual(c['expected_decrease_checks'],c['partitions'])
            self.assertEqual(c['positive_part_checks'],c['partitions'])
            self.assertEqual(c['threshold_errors'],0)
            self.assertEqual(c['nonpositive_information_violations'],0)
            self.assertEqual(c['mean_independent_violations'],0)

    def test_binary_anticorrelation_and_m00(self):
        a=Audit()
        a.partition('binary_action',[1,1],[1,0],[0,0],[1,0],[1,0],[0,1],{})
        self.assertEqual(a.examples['binary_action:increase']['change'],'1/2')
        self.assertEqual(a.counts['binary_action']['m00_failure_checks'],1)
        self.assertEqual(self.report['counts']['binary_action']['branches'],217728)
        self.assertEqual(self.report['counts']['binary_action']['m00_failure_checks'],108864)

    def test_positive_information_consumed(self):
        a=Audit()
        a.partition('toy',[1,1],[0,1],[0,1],[0,1],[0,0],[0,1],{})
        x=a.examples['toy:positive_information_consumed']
        self.assertEqual((x['information'],x['consumption'],x['change']),('1/2','1','-1/2'))
        self.assertEqual(a.counts['toy']['information_only_false_increase'],1)
        self.assertIsNone(a.partition('empty',[0],[0],[0],[0],[0],[0],{}))

    def test_holdout_and_refinement(self):
        c=self.report['counts']
        self.assertEqual(c['full_action']['branches'],43556)
        self.assertEqual(c['full_action']['positive_information_consumed'],2804)
        self.assertEqual(c['parity_action']['branches'],39990)
        self.assertEqual(c['posthoc_refinement_action']['comparisons'],36414)
        self.assertEqual(c['posthoc_refinement_action']['strict_increase'],945)
        self.assertEqual(c['posthoc_refinement_information']['strict_increase'],2239)


if __name__=='__main__':unittest.main()
