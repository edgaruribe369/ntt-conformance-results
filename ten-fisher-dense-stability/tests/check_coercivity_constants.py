# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Exact rational checks of dense-weight Hessian coercivity constants."""

from fractions import Fraction
from math import comb
from unittest import TestCase


def product(left, right):
    output = [Fraction(0)] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            output[i + j] += x * y
    return output


def linear_combination(left, right, scale=1):
    output = [Fraction(0)] * max(len(left), len(right))
    for i, coefficient in enumerate(left):
        output[i] += coefficient
    for i, coefficient in enumerate(right):
        output[i] += scale * coefficient
    return output


def bernstein_coefficients(power_coefficients):
    degree = len(power_coefficients) - 1
    return [
        sum(power_coefficients[i] * Fraction(comb(k, i), comb(degree, i))
            for i in range(k + 1))
        for k in range(degree + 1)
    ]


def squared_weight_terms(gamma):
    axial = [1, gamma]
    planar = [1 + gamma / 2, -gamma / 2]
    numerator = linear_combination(
        product([4, 2], planar), product([4, -1], axial)
    )
    ab = product(axial, planar)
    denominator = product([1, 1], product(product(ab, ab), ab))
    return product(numerator, numerator), denominator


class CoercivityConstantsTests(TestCase):
    def test_weight_bounds_by_bernstein_polynomials(self):
        numerator, denominator = squared_weight_terms(Fraction(3, 4))
        upper = linear_combination([36 * d for d in denominator], numerator, -1)
        self.assertEqual(min(bernstein_coefficients(upper)), Fraction(427, 128))

        numerator, denominator = squared_weight_terms(Fraction(19, 25))
        lower = linear_combination(numerator, denominator, -Fraction(17, 5) ** 2)
        self.assertEqual(
            min(bernstein_coefficients(lower)), Fraction(466148, 390625)
        )

    def test_invariant_block(self):
        weighted_minimum = Fraction(17, 5)
        weighted_maximum = Fraction(6)
        determinant_lower = (
            weighted_minimum**2 * Fraction(25, 8) * Fraction(17, 8)
            - weighted_maximum**2 * Fraction(11, 8) ** 2
        )
        self.assertEqual(determinant_lower, Fraction(557, 64))

    def test_sector_lower_constants(self):
        scalar_right = Fraction(1, 45)
        skew_right = Fraction(1, 36)
        symmetric_traceless_right = Fraction(1, 100) - Fraction(1, 225)
        self.assertEqual(symmetric_traceless_right, Fraction(1, 180))
        common = min(scalar_right, skew_right, symmetric_traceless_right)
        self.assertEqual(common, Fraction(1, 180))
        self.assertEqual(common * Fraction(17, 5) / 3, Fraction(17, 2700))
