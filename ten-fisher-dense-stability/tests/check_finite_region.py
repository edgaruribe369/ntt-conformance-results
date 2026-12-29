# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Check the rational constants in the nonlinear regional stability theorem."""

from fractions import Fraction as F
from unittest import TestCase


class FiniteRegionTests(TestCase):
    def test_nonlinear_remainder_and_loewner_region(self):
        delta = F(4, 25)
        remainder = F(1, 2) - delta**2 / (6 * (1 - delta))
        self.assertEqual(remainder, F(1559, 3150))
        self.assertEqual(remainder / delta, F(38975, 12600))
        coefficient = (remainder - 3 * delta) * F(17, 900) / 9
        self.assertEqual(coefficient, F(799, 25515000))
        self.assertGreater(coefficient, F(1, 32000))

    def test_direct_spectral_cap_and_dense_example(self):
        s_cap = F(20, 7) * F(94, 75) * F(19, 22)
        self.assertEqual(F(1559, 3150) - F(4, 25) * s_cap, F(17, 173250))
        minimum_candidate_eigenvalue = F(75, 94)
        self.assertGreater(minimum_candidate_eigenvalue, F(1, 2))
        self.assertLess(1 + F(1, 2) / minimum_candidate_eigenvalue, 3)
        # H and T each have Frobenius norm sqrt(2). The perturbation is H⊗T/2.
        dense_distance_squared = F(1, 4) * 2 * 2
        self.assertEqual(dense_distance_squared, 1)
        self.assertEqual(dense_distance_squared / 100, F(1, 100))

    def test_refined_region_uses_two_largest_eigenvalues(self):
        s_cap = F(47, 75) * 7
        self.assertGreater(F(1559, 3150) - F(14, 125) * s_cap, 0)
        self.assertLess(4 + F(8, 11) * 4, 7)
