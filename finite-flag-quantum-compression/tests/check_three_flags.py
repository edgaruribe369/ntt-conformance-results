"""Arithmetic checks of the three-sector intermediate-range construction."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from math import isclose, sqrt
from unittest import TestCase


class ThreeFlagSpectrum(TestCase):
    def test_trine_blocks_and_complement_dimensions(self):
        # Real 2D projectors at angles 0, 120 and 240 degrees.
        root3 = sqrt(3)
        trine = ((1, 0), (-1 / 2, root3 / 2), (-1 / 2, -root3 / 2))
        for i in range(2):
            for j in range(2):
                expected = F(3, 2) if i == j else 0
                self.assertAlmostEqual(sum(v[i] * v[j] for v in trine), expected)
        for b in range(2, 30):
            for m in range((3 * b) // 2 + 1, 2 * b):
                r, k = m - b, 2 * b - m
                self.assertEqual(k + 2 * r, m)
                self.assertEqual((k + r, k + r, 2 * k + r - k), (b, b, b))
                self.assertEqual(3 * k * 2 + 2 * (r - k) * F(3, 2), 3 * b)
                score = (3 * k * sqrt(2) + 2 * (r - k) * sqrt(1.5)) ** 2 / (3 * m * m)
                self.assertLess(score, b / m)

    def test_three_flag_ranges_join_at_both_endpoints(self):
        for b in range(2, 30, 2):
            for m in (3 * b // 2, 2 * b):
                r, k = m - b, 2 * b - m
                middle = (3 * k * sqrt(2) + 2 * (r - k) * sqrt(1.5)) ** 2 / (3 * m * m)
                self.assertTrue(isclose(middle, b / m))
