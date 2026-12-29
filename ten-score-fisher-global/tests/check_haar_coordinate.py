# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Verify the low-degree Haar moment bounds with exact rational arithmetic."""

from fractions import Fraction
from math import factorial
from unittest import TestCase


def moment(a, b, degree):
    return Fraction(
        factorial(a + degree) * factorial(b), factorial(a + b + degree + 1)
    )


def leading_minors(a, b, bound):
    size = 1 + (4 - a - b) // 2

    def entry(degree):
        return ((bound - 1) * moment(a, b, degree)
                + 4 * moment(a, b, degree + 1)
                - 4 * moment(a, b, degree + 2))

    # Symmetric elimination, recording the successive positive pivots' products.
    matrix = [[entry(i + j) for j in range(size)] for i in range(size)]
    minors = []
    running = Fraction(1)
    for k in range(size):
        pivot = matrix[k][k]
        running *= pivot
        minors.append(running)
        for i in range(k + 1, size):
            for j in range(k + 1, size):
                matrix[i][j] -= matrix[i][k] * matrix[k][j] / pivot
    return minors


class HaarCoordinateTests(TestCase):
    def test_all_phase_blocks_admit_rational_cap(self):
        for total in (0, 2, 4):
            for a in range(total + 1):
                self.assertTrue(all(value > 0 for value in
                                    leading_minors(a, total - a, Fraction(3, 4))))

    def test_non_neutral_blocks_stay_below_two_thirds(self):
        for total in (2, 4):
            for a in range(total + 1):
                self.assertTrue(all(value > 0 for value in
                                    leading_minors(a, total - a, Fraction(2, 3))))

    def test_neutral_blocks_have_exact_even_characteristic_polynomial(self):
        # t is uniform on [-1,1]. The even block is in the basis
        # 1, sqrt(5)*(3*t^2-1)/2 and odd block is sqrt(3)*t.
        second, fourth, sixth = Fraction(1, 3), Fraction(1, 5), Fraction(1, 7)
        even_11 = second
        even_22 = Fraction(5, 4) * (9 * sixth - 6 * fourth + second)
        even_12_sq = Fraction(5, 4) * (3 * fourth - second) ** 2
        half_trace = (even_11 + even_22) / 2
        discriminant = ((even_11 - even_22) / 2) ** 2 + even_12_sq
        self.assertEqual(half_trace, Fraction(15, 35))
        self.assertEqual(discriminant, Fraction(120, 35**2))
        self.assertEqual(3 * fourth, Fraction(3, 5))
        self.assertLess(discriminant, (Fraction(3, 4) - half_trace) ** 2)
        self.assertGreater(discriminant, (Fraction(2, 3) - half_trace) ** 2)

    def test_global_gap_constant(self):
        cap = Fraction(9, 2) * Fraction(94, 75) * Fraction(3, 4)
        self.assertEqual(cap, Fraction(423, 100))
        nonlinear = Fraction(1559, 3150) - Fraction(14, 125) * cap
        self.assertEqual(nonlinear, Fraction(4166, 196875))
        gap = nonlinear * Fraction(17, 900) / cap**2
        self.assertEqual(gap, Fraction(283288, 12681592875))
        self.assertGreater(gap, Fraction(1, 45000))
