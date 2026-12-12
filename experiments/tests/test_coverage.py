import unittest
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
from experiments.coverage import (ROWS, FULL, minimum_dnf, dnf_mask, positive_dnf, monotone,
    candidates, matched, gap_masks, run, gap, export, certify, render_dnf)


class CoverageTests(unittest.TestCase):
    def test_all_masks_reconstruct(self):
        for m in range(FULL + 1):
            self.assertEqual(dnf_mask(minimum_dnf(m)), m)
            if monotone(m):
                self.assertEqual(dnf_mask(positive_dnf(m)), m)
        self.assertEqual(minimum_dnf(0), ())
        self.assertEqual(minimum_dnf(FULL), ((-1, -1, -1),))

    def test_minimal_candidate_grammar(self):
        terms, laws = candidates()
        self.assertEqual(len(terms), 18)
        self.assertEqual(len(laws), len(set(laws)))
        self.assertTrue(all(not matched(l, r) and not matched(r, l) for l, r in laws))

    def test_refinement_and_partition(self):
        r = run()
        self.assertEqual(r['candidate_count'], 15722)
        self.assertEqual(r['source_survivors'], 3218)
        self.assertEqual(r['exact_survivors'], 756)
        self.assertEqual(r['false_source_accepts'], 2462)
        self.assertEqual(len(r['classes']), 99)
        self.assertEqual(len(r['predicate_library']), 51)
        self.assertEqual(sum(g['count'] for g in r['classes']), 756)
        self.assertEqual(r['weighted_checks'], 756 * 32)
        self.assertEqual({w['row'] for w in r['counterexamples']}, {3, 5})
        for w in r['counterexamples']:
            self.assertLess(gap(w['law'], w['row']), 0)
        for g in r['classes']:
            self.assertTrue(all(gap_masks(law) == g['masks'] for law in g['laws']))

    def test_submodularity_rediscovered(self):
        a, b, c = (sum(1 << i for i, row in enumerate(ROWS) if row[j]) for j in range(3))
        law = (tuple(sorted((a | b, a | c))), tuple(sorted((a, a | b | c))))
        r = run()
        g = next(g for g in r['classes'] if law in g['laws'])
        self.assertEqual(g['masks'], (8, 0))
        self.assertEqual(minimum_dnf(8), ((0, 1, 1),))
        self.assertEqual(g['count'], 37)

    def test_preserves_lean_proxy_name(self):
        from unittest.mock import patch
        import subprocess
        with TemporaryDirectory() as d:
            root=Path(d)
            manager=root/'elan'
            manager.write_text('proxy')
            proxy=root/'lean'
            proxy.symlink_to(manager)
            out=root/'out'
            m=export(run(),out)
            with patch('experiments.coverage.shutil.which',return_value=str(proxy)), patch(
                    'experiments.coverage.subprocess.run',
                    return_value=subprocess.CompletedProcess([],1,stdout='not Lean',stderr='')) as runner:
                self.assertEqual(certify(out,m,'lean')['status'],'lean_not_verified')
                self.assertEqual(runner.call_args.args[0][0],str(proxy))

    def test_export_and_missing_compiler(self):
        with TemporaryDirectory() as d:
            m = export(run(), d)
            self.assertEqual(len(m['theorems']), 34)
            self.assertEqual(m['total_classes'], 99)
            self.assertEqual(m['certified_class_candidates'], 32)
            s = (Path(d)/'Coverage.lean').read_text()
            self.assertNotIn('sorry', s)
            self.assertEqual(s.count('#print axioms '), 34)
            self.assertEqual(certify(d, m, '__missing_lean_executable__')['status'], 'lean_not_verified')


if __name__ == '__main__':
    unittest.main()
