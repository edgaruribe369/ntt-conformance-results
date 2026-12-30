"""Exact checks of Dirichlet-moment parity and the Haar score limits."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from collections import defaultdict
from fractions import Fraction
from math import comb, factorial
import unittest


def angular_polynomial(degree):
    """Polynomial multiplying the fixed even-step denominator.

    A partition records which power sums multiply its coefficient.
    The exponential is exp(sum_{j>=2} H_j z^j/(2j)).
    """
    coefficients = [{(): Fraction(1)}]
    for order in range(1, degree + 1):
        current = defaultdict(Fraction)
        for part in range(2, order + 1):
            for partition, value in coefficients[order - part].items():
                key = tuple(sorted((*partition, part)))
                current[key] += value / (2 * order)
        coefficients.append(current)
    multiplier = factorial(degree) * 2**degree
    return {partition: multiplier * value
            for partition, value in coefficients[degree].items()}


def score_coefficient(order, gamma, inverse_mass, root_mass):
    """Taylor coefficient around gamma for the sum of the two root terms."""
    negative_binomial = Fraction((-1)**order * comb(2 * order, order), 4**order)
    return negative_binomial * (inverse_mass - root_mass / (2 * order - 1)) / gamma**order


def odd_limit(k, gamma, spread, skew, inverse_mass, root_mass):
    """Coefficients of X, Y and X^2-Var(X) for degree 2k-1 controls."""
    even = factorial(2 * k) // factorial(k)
    lower_even = factorial(2 * k - 2) // factorial(k - 1)
    odd_spread = Fraction()
    if k >= 2:
        odd_spread = Fraction(4 * factorial(2 * k - 1), 3 * factorial(k - 2))
        odd_spread *= spread**(k - 2) * skew
    fe = score_coefficient(2 * k, gamma, inverse_mass, root_mass)
    fo = score_coefficient(2 * k + 1, gamma, inverse_mass, root_mass)
    coefficient_x = fe * (2 * k) * gamma**(2 * k - 1) * (
        even * spread**k + odd_spread
    )
    coefficient_x += fo * (2 * k + 1) * gamma**(2 * k) * even * spread**k
    coefficient_y = fe * k * even * gamma**(2 * k) * spread**(k - 1)
    coefficient_square = fe * comb(2 * k, 2) * gamma**(2 * k - 2)
    coefficient_square *= lower_even * spread**(k - 1)
    return coefficient_x, coefficient_y, coefficient_square


def worked_variance(coefficients):
    """Variance and covariance constants at gamma=1/2, rho=1/4."""
    a, b, c = coefficients
    vx, cov, vy = Fraction(5, 96), Fraction(-3, 32), Fraction(15, 64)
    return a*a*vx + 2*a*b*cov + b*b*vy + 2*c*c*vx*vx


class ParityConstantsChecks(unittest.TestCase):
    def test_dirichlet_partition_parity_through_degree_twelve(self):
        for k in range(2, 7):
            even = angular_polynomial(2 * k)
            odd = angular_polynomial(2 * k - 1)
            self.assertEqual(even[(2,) * k], Fraction(factorial(2*k), factorial(k)))
            self.assertEqual(
                odd[(2,) * (k - 2) + (3,)],
                Fraction(4 * factorial(2*k - 1), 3 * factorial(k - 2)),
            )
            self.assertEqual([p for p in even if len(p) == k], [(2,) * k])
            self.assertEqual(
                [p for p in odd if len(p) == k - 1],
                [(2,) * (k - 2) + (3,)],
            )

    def test_balanced_degree_three_and_degree_four(self):
        gamma, spread, mass = Fraction(1, 2), Fraction(1, 4), Fraction(1, 2)
        coefficients = odd_limit(2, gamma, spread, Fraction(), mass, mass)
        self.assertEqual(coefficients, (
            Fraction(-15, 128), Fraction(45, 64), Fraction(45, 32)
        ))
        self.assertEqual(worked_variance(coefficients) * 4**6, Fraction(37425, 64))
        even_x = score_coefficient(5, gamma, mass, mass) * 60 * gamma**4 * spread**2
        self.assertEqual(worked_variance((even_x, 0, 0)) * 4**6, Fraction(18375, 128))

    def test_mark_saves_fifth_control(self):
        gamma, spread = Fraction(1, 2), Fraction(1, 4)
        u, v = Fraction(1, 10), Fraction(9, 10)
        self.assertEqual(score_coefficient(5, gamma, u, v), 0)
        coefficients = odd_limit(3, gamma, spread, Fraction(), u, v)
        self.assertEqual(coefficients, (
            Fraction(-315, 4096), Fraction(189, 2048), Fraction(189, 1024)
        ))
        self.assertEqual(worked_variance(coefficients) * 4**8, Fraction(1025325, 4096))


if __name__ == "__main__":
    unittest.main()
