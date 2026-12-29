# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Verify hard-edge weights with rational half-integer gamma values."""

from fractions import Fraction
from math import factorial
import unittest


def multiply(left, right):
    """Multiply a pair of exact values represented by c*pi**(p/2)."""
    return left[0] * right[0], left[1] + right[1]


def divide(numerator, denominator):
    return numerator[0] / denominator[0], numerator[1] - denominator[1]


def gamma_half(z):
    """Gamma at integers or half integers, in the exact representation."""
    z = Fraction(z)
    if z.denominator == 1:
        return Fraction(factorial(int(z) - 1)), 0
    if z.denominator != 2:
        raise ValueError("Expected an integer or half integer")
    coefficient = Fraction(1)
    while z > Fraction(1, 2):
        z -= 1
        coefficient *= z
    while z < Fraction(1, 2):
        coefficient /= z
        z += 1
    return coefficient, 1


def selberg(size, a, b, gamma):
    result = Fraction(1), 0
    for j in range(size):
        numerator = multiply(gamma_half(a + j * gamma), gamma_half(b + j * gamma))
        numerator = multiply(numerator, gamma_half(1 + (j + 1) * gamma))
        denominator = multiply(
            gamma_half(a + b + (size + j - 1) * gamma), gamma_half(1 + gamma)
        )
        result = multiply(result, divide(numerator, denominator))
    return result


def coefficient(n, d, k, gamma):
    rank = min(d, n - k)
    a = gamma * (k - d + 1)
    b = gamma * (abs(n - k - d) + 1)
    shifted_a = a + 2 * gamma - Fraction(1, 2)
    s = a - Fraction(1, 2)
    if rank > 1:
        shifted_mean = (rank - 1) * (shifted_a + (rank - 2) * gamma) / (
            shifted_a + b + 2 * (rank - 2) * gamma
        )
    else:
        shifted_mean = Fraction(0)
    hard_trace = d - rank + shifted_mean
    ratio = divide(selberg(rank - 1, shifted_a, b, gamma), selberg(rank, a, b, gamma))
    hard_edge = multiply((rank * hard_trace, 0), ratio)
    if s.denominator == 1:
        factorial_ratio = Fraction(1)
        for j in range(int(s)):
            factorial_ratio *= -Fraction(2 * j + 1, 2 * j + 2)
        kernel = factorial_ratio, 0
    else:
        kernel = divide(multiply(gamma_half(a), gamma_half(-s)), (Fraction(1), 1))
    return s, hard_trace, hard_edge, multiply(hard_edge, kernel)


class SelbergBoundaryTests(unittest.TestCase):
    def test_corank_one_field_change(self):
        real = coefficient(4, 2, 3, Fraction(1, 2))
        complex_ = coefficient(4, 2, 3, Fraction(1))
        self.assertEqual(real, (Fraction(1, 2), 1, (1, 0), (-2, 0)))
        self.assertEqual(complex_, (Fraction(3, 2), 1, (6, 0), (8, 0)))

    def test_ordinary_and_forced_unit_cases(self):
        records = (
            (7, 2, 4, Fraction(1), Fraction(5, 2), (-Fraction(15360, 143), 0)),
            (9, 2, 5, Fraction(1, 2), Fraction(3, 2), (Fraction(175, 32), 2)),
            (9, 4, 6, Fraction(1), Fraction(5, 2), (-Fraction(64225280, 26741), 0)),
            (9, 4, 6, Fraction(1, 2), Fraction(1), (-Fraction(945, 32), 0)),
        )
        for n, d, k, gamma, exponent, expected in records:
            with self.subTest(n=n, d=d, k=k, gamma=gamma):
                s, mean, _, result = coefficient(n, d, k, gamma)
                self.assertEqual(s, exponent)
                self.assertEqual(result, expected)
                self.assertEqual(
                    mean,
                    (d - 1) * (gamma * (k + 1) - Fraction(1, 2))
                    / (gamma * n - Fraction(1, 2)),
                )


if __name__ == "__main__":
    unittest.main()
