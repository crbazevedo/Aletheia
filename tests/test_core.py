import copy
import tempfile
import unittest
from pathlib import Path
from aletheia.engine import benchmark, evaluate, universe, search, size, normalize, V
from aletheia.journal import append, read, verify


class EngineTests(unittest.TestCase):
    def test_truth_tables(self):
        vals, mask = universe(2)
        self.assertEqual(vals, (12, 10))
        self.assertEqual(evaluate(('not', ('and', V(0), V(1))), vals, mask), 7)
        self.assertEqual(normalize(('and', V(2), V(2))), (('and', V(0), V(0)), 1))

    def test_exhaustive_semantics_and_minimality(self):
        # Independent syntax enumerator (no semantic pruning).
        vals, mask = universe(2)
        layers = {1: [V(0), V(1)]}
        reference = {}
        for k in range(1, 8):
            if k > 1:
                layers[k] = [('not', t) for t in layers[k-1]]
                for a in range(1, k-1):
                    layers[k] += [('and', x, y) for x in layers[a] for y in layers[k-1-a]]
            for t in layers[k]:
                reference.setdefault(evaluate(t, vals, mask), k)
        best, _ = search(2, 7, 100000)
        self.assertEqual({v: size(t) for v,t in best.items()}, reference)

    def test_search_budget(self):
        self.assertEqual(search(3, 9, 3)[1], 3)
        self.assertEqual(search(3, 9, 10)[1], 10)
        with self.assertRaises(ValueError):
            search(3, 9, 2)

    def test_benchmark(self):
        r = benchmark()
        self.assertEqual(r, benchmark())
        self.assertFalse(set(r['train_targets']) & set(r['holdout_targets']))
        self.assertEqual(len(set(r['train_targets']+r['holdout_targets'])), 256)
        self.assertLessEqual(r['compute_matched']['baseline_evaluations'], r['candidate_evaluations'])
        vals, mask = universe(3)
        for v,t in r['witnesses'].items():
            self.assertEqual(evaluate(t, vals, mask, r['selected']), int(v))
        self.assertEqual(len(r['witnesses']), r['holdout']['gained'])


def round_record(id='D1', status='hypothesis'):
    return {'question':'q','theory':'T','baseline':'B','next_question':'q2',
            'nodes':[{'id':id,'kind':'definition','status':status,'statement':'D'}], 'edges':[]}


class JournalTests(unittest.TestCase):
    def test_roundtrip_and_tamper(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'journal.json'
            append(path, round_record())
            r = round_record('D2')
            r['edges'] = [{'premises':['D1'],'conclusion':'D2','status':'hypothesis','assumptions':[]}]
            append(path, r)
            entries = read(path)
            self.assertEqual(set(verify(entries)), {'D1','D2'})
            altered = copy.deepcopy(entries)
            altered[0]['round']['question'] = 'tampered'
            with self.assertRaises(ValueError):
                verify(altered)
            with self.assertRaises(ValueError):
                append(path, round_record())
            self.assertEqual(read(path), entries)

    def test_evidence_and_unknown_refs(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'journal.json'
            with self.assertRaises(ValueError):
                append(path, round_record(status='finite_tested'))
            r = round_record(status='formal_verified')
            r['nodes'][0]['evidence'] = ['untrusted claim']
            with self.assertRaises(ValueError):
                append(path, r)
            r = round_record()
            r['edges'] = [{'premises':['missing'],'conclusion':'D1','status':'hypothesis','assumptions':[]}]
            with self.assertRaises(ValueError):
                append(path, r)
            self.assertFalse(path.exists())


if __name__ == '__main__':
    unittest.main()
