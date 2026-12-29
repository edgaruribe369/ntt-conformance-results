"""Exact rational benchmarks for the conditioned Jacobi tails."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from math import gamma
import unittest


def selberg_two(a, b, g):
    """Two-variable Selberg product with unordered eigenvalues."""
    return (
        gamma(a) * gamma(b) / gamma(a + b + g)
        * gamma(a + g) * gamma(b + g) * gamma(1 + 2 * g)
        / (gamma(a + b + 2 * g) * gamma(1 + g))
    )


class ExactHardEdgeTests(unittest.TestCase):
    def test_surviving_unit_eigenvalue_moments(self):
        root_mean = 2 * (F(2, 3) - F(2, 5))
        inverse_root_mean = 2 * (2 - F(2, 3))
        y_inverse, y_inverse_squared = F(3, 2), F(3)
        self.assertEqual(root_mean, F(8, 15))
        self.assertEqual(inverse_root_mean, F(8, 3))
        self.assertEqual(root_mean + inverse_root_mean + inverse_root_mean * y_inverse, F(36, 5))
        self.assertEqual(inverse_root_mean**2 * (y_inverse_squared - y_inverse**2), F(16, 3))

    def test_surviving_face_tail_constant(self):
        # For r=2,k=2, ordered normalization is 2!/S_2=6.
        j = F(1, 2)
        l = F(3)
        tau = F(8, 3)
        self.assertEqual(6 * j / l * tau**3, F(512, 27))
        for y in (F(1, 2), F(1, 13), F(1, 128)):
            threshold = F(8, 3) / y + F(16, 5)
            self.assertEqual((F(8, 3) / (threshold - F(16, 5)))**3, y**3)

    def test_all_collapse_cancellation(self):
        ratio = selberg_two(.5, 2, .5) / selberg_two(1, 2, .5)
        self.assertAlmostEqual(ratio, 6)
        shifted_trace = 2 * (F(1, 2) + F(1, 2)) / (F(1, 2) + 2 + 1)
        self.assertEqual(shifted_trace, F(4, 7))
        w = 6 * (1 + shifted_trace)
        self.assertEqual(w, F(66, 7))
        self.assertEqual(w * F(12, 11), F(72, 7))
        self.assertEqual(w**2 * (F(6, 5) - F(12, 11)**2), F(216, 245))
        y = F(1, 16)
        self.assertEqual(y**6, (w / (4 * w))**12)


if __name__ == "__main__":
    unittest.main()
