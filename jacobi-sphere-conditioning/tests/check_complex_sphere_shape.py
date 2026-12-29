"""Independent checks of moving-sphere complex Schur shape conditioning."""

# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from math import cos, exp, fsum, lgamma, log, pi, sqrt
import unittest


def beta_power(shape, total, power):
    return exp(lgamma(shape + power) + lgamma(total) - lgamma(shape) - lgamma(total + power))


def beta_integer_moment(shape, total, order):
    result = Fraction(1)
    for j in range(order):
        result *= (shape + j) / (total + j)
    return result


def agm_elliptic(complement):
    a, b = 1.0, complement
    correction = (1 - complement * complement) / 2
    factor = 1.0
    while a - b > 8e-16 * a:
        half_difference = (a - b) / 2
        correction += factor * half_difference**2
        a, b = (a + b) / 2, sqrt(a * b)
        factor *= 2
    first = pi / (2 * a)
    return first, first * (1 - correction)


def moments(determinant):
    complement = determinant / (1 + sqrt(1 - determinant * determinant))
    first, second = agm_elliptic(complement)
    scale = sqrt(1 + complement * complement)
    return 2 * first * scale / pi, 2 * second / (pi * scale)


def schur_coefficients(dimension, moving, c1, c2):
    kappa = (
        beta_power(2, dimension, .5)
        * beta_power(moving, dimension - 1, -.5)
        * beta_power(1, moving / 2, -.5)
    )
    return kappa, c1 + 2 * c2 / 3, c2 * (2 * moving - 1) / (3 * (moving - 1))


def estimator(determinant, coefficient):
    kappa, alpha, beta = coefficient
    j, q = moments(determinant)
    return kappa * (alpha * j + beta * q)


def integrate(function, lower, upper, panels=8192):
    interval = (upper - lower) / panels
    return interval / 3 * (
        function(lower) + function(upper) +
        fsum((4 if i % 2 else 2) * function(lower + i * interval) for i in range(1, panels))
    )


def expectancy(moving, function):
    # E=-(p-1)log(delta) is unit exponential.
    return integrate(lambda e: exp(-e) * function(exp(-e / (moving - 1))), 0, 42)


class ComplexMovingSphereChecks(unittest.TestCase):
    def test_beta_product_for_shape(self):
        for p in (2, 3, 4, 9):
            a = Fraction(p - 1, 2)
            for order in range(1, 7):
                row_mass = beta_integer_moment(a + Fraction(1, 2), a + 1, order)
                row_direction = beta_integer_moment(a, a + Fraction(1, 2), order)
                self.assertEqual(row_mass * row_direction, a / (a + order))

    def test_mean_matches_original_projector(self):
        c1, c2 = .7, 1.4
        for n, p in ((3, 2), (4, 3), (10, 4), (12, 11)):
            kappa, alpha, beta = schur_coefficients(n, p, c1, c2)
            expected_mean = (c1 + c2) * beta_power(2, n, .5) * beta_power(1, n - 1, -.5)
            self.assertAlmostEqual(
                expectancy(p, lambda d: estimator(d, (kappa, alpha, beta))),
                expected_mean,
                places=8,
            )

    def test_sphere_amplitude_at_fixed_shape(self):
        for n, p, d in ((6, 3, .28), (8, 6, .19), (12, 4, .81)):
            c1, c2 = 2.0, .3
            larger, smaller = (1 + sqrt(1-d*d))/2, (1-sqrt(1-d*d))/2
            def q(angle):
                return smaller + (larger - smaller) * cos(angle)**2
            inv_ang = 2 / pi * integrate(lambda angle: q(angle) ** -.5, 0, pi/2)
            root_ang = 2 / pi * integrate(lambda angle: sqrt(q(angle)), 0, pi/2)
            m_plus, m_minus = (beta_power(2, n, sign) for sign in (.5, -.5))
            complement = (m_minus - m_plus) / (n - 2)
            inv_radius = beta_power(p, n - 1, -.5) * beta_power(1, p / 2, -.5)
            root_radius = beta_power(p, n - 1, .5) * beta_power(1, p / 2, .5)
            expected = (
                (c1 * m_plus + c2 * complement) * inv_radius * inv_ang
                + c2 * (m_minus - complement) * root_radius * root_ang
            )
            self.assertAlmostEqual(estimator(d, schur_coefficients(n, p, c1, c2)), expected, places=10)

    def test_p3_calibration_quantile_and_tail(self):
        coeff = schur_coefficients(4, 3, 1, 1)
        self.assertAlmostEqual(coeff[0], 12*pi/35)
        self.assertAlmostEqual(estimator(1, coeff), 5*pi*sqrt(2)/7)
        self.assertAlmostEqual(expectancy(3, lambda d: estimator(d, coeff)), 128/35, places=8)
        quantiles = [estimator(sqrt(epsilon), coeff) for epsilon in (.6, .25, .1, .01)]
        self.assertEqual(sorted(quantiles), quantiles)
        delta = 1e-7
        x = estimator(delta, coeff)
        self.assertAlmostEqual(2*log(delta) + 7*x/4, log(64)+1, places=10)

    def test_large_sphere_moment_scaling(self):
        c1, c2 = .4, .9
        scale = pi*(9*c1 + 5*c2)/32
        deviations = []
        for p in (64, 256, 1024):
            coeff = schur_coefficients(3*p, p, c1, c2)
            floor = estimator(1, coeff)
            delta = lambda d: p*(estimator(d, coeff)-floor)
            first = expectancy(p, delta)
            second = expectancy(p, lambda d: delta(d)**2)
            deviations.append(abs(first-scale) + abs(second-first**2-scale**2))
        self.assertGreater(deviations[0], deviations[1])
        self.assertGreater(deviations[1], deviations[2])
        self.assertLess(deviations[2], .002)


if __name__ == "__main__":
    unittest.main()
