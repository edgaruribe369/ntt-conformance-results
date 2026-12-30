"""Exact constant checks for a rank-three reflected Jacobi shape."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from unittest import TestCase, main


def cubic_and_quartic(rank, gamma, inverse_weight, root_weight):
    """Evaluate radial cumulants and spherical angular coefficients."""
    beta = 1 - gamma
    a, b = inverse_weight, root_weight
    inverse_derivative = -a / (2 * gamma)
    root_derivative = b / (2 * gamma)
    derivative = inverse_derivative + root_derivative
    second_derivative = (3 * a - b) / (4 * gamma**2)
    variance = 2 * gamma * beta / rank
    skew = 8 * gamma * beta * (beta - gamma) / rank**2
    radial_g1 = 2 * gamma / beta**3
    radial_g2 = 2 * (1 + 2 * gamma) / beta**4
    sphere_denominator = rank * (rank + 2) * (rank + 4) * (rank + 6)
    angular_linear = (35 * a - 5 * b) / 128
    radial_quartic = -beta / 8 * derivative * 4 * gamma**3 / beta**5 * variance
    radial_mixed = (
        derivative * radial_g1**2 * skew
        + (2 * derivative * radial_g1 * radial_g2 + second_derivative * radial_g1**2)
        * variance**2
    ) * beta**2 / 32
    angular_mixed = (
        -beta / 4 * radial_g1 * variance
        * (3 * inverse_derivative - root_derivative) / (4 * rank * (rank + 2))
    )
    cubic = (
        -beta / 6 * derivative * 3 * gamma**2 / beta**4 * variance
        + (b - 5 * a) / (2 * rank * (rank + 2) * (rank + 4))
    )
    return (
        cubic,
        radial_quartic + 48 * angular_linear / sphere_denominator,
        radial_mixed + angular_mixed + 12 * angular_linear / sphere_denominator,
    )


def radius_moment(power):
    result = Fraction(4**power)
    for j in range(power):
        result *= Fraction(5, 2) + j
    return result


class ReflectionConstants(TestCase):
    def test_coefficients_at_the_pure_moving_threshold(self):
        gamma = Fraction(1, 11)
        l3, a4, b22 = cubic_and_quartic(3, gamma, Fraction(1, 2), Fraction(1))
        self.assertEqual(l3, -Fraction(67, 8400))
        self.assertEqual(a4, Fraction(1229, 252000))
        self.assertEqual(b22, Fraction(659, 252000))
        self.assertEqual(100 * (a4 / 2 + b22), Fraction(283, 560))
        half_log_density = gamma * (1 - 2 * gamma) / (6 * (1 - gamma)**2)
        self.assertEqual(1000 * l3 * half_log_density, -Fraction(67, 560))

    def test_balanced_moving_dimension(self):
        _, a4, b22 = cubic_and_quartic(3, Fraction(1, 2), Fraction(11, 13), Fraction(1))
        self.assertEqual(a4 / 2 + b22, Fraction(109, 1820))

    def test_gaussian_polynomial_variances(self):
        c4, c6 = Fraction(283, 560), -Fraction(67, 560)
        var_q = radius_moment(2) - radius_moment(1)**2
        var_q2 = radius_moment(4) - radius_moment(2)**2
        mean_s2 = radius_moment(3) / 18
        var_s2 = radius_moment(6) / 180 - mean_s2**2
        cov_q2_s2 = radius_moment(5) / 18 - radius_moment(2) * mean_s2
        var = c4**2 * var_q2 + c6**2 * var_s2 + 2 * c4 * c6 * cov_q2_s2
        self.assertEqual(var, Fraction(1399393, 280))
        cov_q = 8 * c4 * radius_moment(2) + 12 * c6 * mean_s2
        self.assertEqual(cov_q, 365)
        optimum = -cov_q / var_q
        self.assertEqual(optimum, -Fraction(73, 8))
        self.assertEqual(var - cov_q**2 / var_q, Fraction(233409, 140))
        pure_moving = -Fraction(181, 40)
        self.assertEqual(var + 2 * pure_moving * cov_q + pure_moving**2 * var_q,
                         Fraction(70381, 28))


if __name__ == "__main__":
    main()
