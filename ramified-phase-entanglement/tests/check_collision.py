"""Independent finite-depth purity checks for two three-critical-point quartics."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from collections import Counter
from fractions import Fraction
from unittest import TestCase


def collide(x):
    return (x * x - 1) ** 2


def separate(x):
    return x**4 - 8 * x**3 + 10 * x * x


def normalized_purity(polynomial, depth):
    modulus = 7**depth
    counts = Counter(polynomial(x) % modulus for x in range(modulus))
    return Fraction(sum(count * count for count in counts.values()), modulus)


def square_normalized_purity(depth):
    half_rounded_up = (depth + 1) // 2
    return Fraction(12, 7) * half_rounded_up + Fraction(7) ** (depth - 2 * half_rounded_up)


class CollisionChecks(TestCase):
    def test_finite_purity_identifies_collision(self):
        for depth in range(2, 7):
            chart = square_normalized_purity(depth - 2)
            self.assertEqual(normalized_purity(collide, depth), 5 * chart + Fraction(12, 7))
            self.assertEqual(normalized_purity(separate, depth), 3 * chart + Fraction(4, 7))

    def test_two_depth_difference_recovers_exact_coefficients(self):
        for depth in (2, 3, 4):
            for polynomial, expected_slope in ((collide, Fraction(30, 7)),
                                               (separate, Fraction(18, 7))):
                observed_slope = (normalized_purity(polynomial, depth + 2)
                                  - normalized_purity(polynomial, depth)) / 2
                self.assertEqual(observed_slope, expected_slope)

    def test_exact_concentration_gap_at_fixed_target(self):
        modulus, target = 7**4, 49
        for polynomial, expected in ((collide, Fraction(2252, 2303)), (separate, Fraction(1))):
            counts = Counter(polynomial(x) % modulus for x in range(modulus))
            weights = sorted(counts.values(), reverse=True)
            prefix = 0
            constraints = []
            for j in range(target):
                constraints.append(Fraction(modulus - prefix, modulus) / (1 - Fraction(j, target)))
                prefix += weights[j]
            self.assertEqual(min(constraints), expected)

    def test_shared_critical_value_with_opposite_or_same_unit_cosets(self):
        for depth in range(2, 6):
            chart_depth = depth - 2
            chart = square_normalized_purity(chart_depth)
            zero = Fraction(7) ** (chart_depth - 2 * ((chart_depth + 1) // 2))
            opposite = normalized_purity(lambda x: collide(x) * x, depth)
            same = normalized_purity(lambda x: collide(x) * (x + 3), depth)
            self.assertEqual(opposite, 2 * chart + 2 * zero + Fraction(13, 7))
            self.assertEqual(same, 4 * chart + Fraction(11, 7))
