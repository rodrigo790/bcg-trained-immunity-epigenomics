import numpy as np, unittest
from counts import contrast


class CountContrastTest(unittest.TestCase):
    def test_effect_and_library_offset(self):
        a = np.array([[10.0, 20, 30, 40]])
        beta, _, _ = contrast(a, a * 2, np.zeros(4))
        self.assertAlmostEqual(beta[0], 1.0)
        beta, _, _ = contrast(a, a * 2, np.log([2] * 4))
        self.assertAlmostEqual(beta[0], 0.0)
