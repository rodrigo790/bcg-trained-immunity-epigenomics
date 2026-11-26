import unittest
from analysis import paired


class PairTest(unittest.TestCase):
    def test_incomplete_visit(self):
        cols = [
            f"300BCG{i}_d{d}_PBMC"
            for i, d in [(1, 0), (2, 0), (3, 0), (1, 14), (2, 14)]
        ]
        a, b = paired(cols, 14)
        self.assertEqual(len(a), 2)
        self.assertTrue(all(x.replace("d0", "d14") == y for x, y in zip(a, b)))
