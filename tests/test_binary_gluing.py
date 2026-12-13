import unittest
from aletheia.binary_gluing import run

class BinaryGluingTests(unittest.TestCase):
    def test_exhaustive(self):
        self.assertEqual(run()['total'],729)
