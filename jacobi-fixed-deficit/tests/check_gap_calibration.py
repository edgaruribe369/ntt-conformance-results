"""Independent deterministic calibrations for the fixed-deficit Wishart limit."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from math import cosh, exp, factorial, fsum, gamma, log, pi, sqrt
import unittest


def simpson(function, lower, upper, panels=8192):
    step = (upper - lower) / panels
    interior = fsum(
        (4 if j % 2 else 2) * function(lower + step * j)
        for j in range(1, panels)
    )
    return (function(lower) + interior + function(upper)) * step / 3


def scaled_bessel(order, gap):
    """Return exp(gap) K_order(gap) via the real-line integral."""
    return simpson(
        lambda t: exp(-gap * (cosh(t) - 1)) * cosh(order * t),
        0,
        12,
    )


def conditional_trace_moments(deficit, gap):
    """Direct quadrature of moments given the half-gap of a 2x2 Wishart."""
    power = (deficit - 3) / 2

    def weight(s):
        # v = gap + s^2 absorbs the singularity at deficit two.
        return 2 * s ** (deficit - 2) * (2 * gap + s * s) ** power * exp(-s * s)

    z = simpson(weight, 0, 12)
    mean = simpson(lambda s: (gap + s * s) * weight(s), 0, 12) / z
    second = simpson(lambda s: (gap + s * s) ** 2 * weight(s), 0, 12) / z
    return mean, second


def rising(value, power):
    result = Fraction(1)
    for offset in range(power):
        result *= value + offset
    return result


class WishartGapCalibrationTests(unittest.TestCase):
    def test_direct_conditional_quadrature_matches_bessel_recurrence(self):
        for deficit in (2, 3, 4, 6):
            order = (deficit - 2) / 2
            for gap in (0.04, 0.7, 3.0, 15.0):
                mean, second = conditional_trace_moments(deficit, gap)
                bessel_mean = gap * scaled_bessel(order + 1, gap) / scaled_bessel(order, gap)
                self.assertAlmostEqual(mean, bessel_mean, places=10)
                self.assertAlmostEqual(second, gap**2 + (deficit - 1) * mean, places=9)

    def test_gamma_exponential_product_moments(self):
        for q in (1, 2, 3, 5, 12):
            for k in range(1, 7):
                # (gap/trace)^2 is beta(1,(q-1)/2), degenerate at one for q=1.
                power_from_trace_and_shape = rising(q, 2 * k) * factorial(k) / rising(
                    Fraction(q + 1, 2), k
                )
                power_from_gamma_mixture = 4**k * rising(Fraction(q, 2), k) * factorial(k)
                self.assertEqual(power_from_trace_and_shape, power_from_gamma_mixture)

    def test_gamma_product_posterior_recovers_trace_moment(self):
        for q in (1, 2, 3, 6):
            order = q / 2 - 1
            for gap in (0.03, 0.3, 3.0, 12.0):
                z = scaled_bessel(order, gap)
                from_gamma = gap * scaled_bessel(order + 1, gap) / z
                from_exponential = q - 2 + gap * scaled_bessel(order - 1, gap) / z
                self.assertAlmostEqual(from_gamma, from_exponential, places=10)

    def test_half_gap_survival_closed_cases(self):
        for q in (1, 2, 3, 5):
            for gap in (0.03, 0.4, 2.0, 15.0):
                survival = (
                    2 ** (1 - q / 2) / gamma(q / 2) * gap ** (q / 2)
                    * exp(-gap) * scaled_bessel(q / 2, gap)
                )
                self.assertGreater(survival, 0.0)
                self.assertLess(survival, 1.0)
                if q == 1:
                    self.assertAlmostEqual(survival, exp(-gap), places=12)
                if q == 3:
                    self.assertAlmostEqual(survival, (1 + gap) * exp(-gap), places=12)

    def test_exact_variances_for_q1_and_q3(self):
        for q, expected in ((1, Fraction(25, 16)), (3, Fraction(77, 16))):
            linear = -Fraction(q + 1, 4)
            quadratic = Fraction(3, 8)
            # In both cases M_1-E[M_1] is Delta-E[Delta].
            gap_shape = (q + 1) // 2
            delta_moments = [rising(gap_shape, k) for k in range(5)]
            variance = (
                linear**2 * (delta_moments[2] - delta_moments[1] ** 2)
                + 2 * linear * quadratic * (delta_moments[3] - delta_moments[1] * delta_moments[2])
                + quadratic**2 * (delta_moments[4] - delta_moments[2] ** 2)
            )
            self.assertEqual(variance, expected)

    def test_stretched_exponential_survival_prefactor(self):
        for q in (1, 3):
            a = -(q + 1) / 4
            b = 3 / 8
            w = (q - 1) / 2
            const = sqrt(pi) * 2 ** (-w) / gamma(q / 2)
            for x in (10_000.0, 16_000_000.0):
                # For q=1,3, M_1-q = Delta - (q+1)/2 exactly.
                offset = -a * (q + 1) / 2 - 2 * q * b
                threshold = (-a + sqrt(a * a + 4 * b * (x - offset))) / (2 * b)
                log_actual = -threshold if q == 1 else log(1 + threshold) - threshold
                log_approx = log(const) + w / 2 * log(x / b) + a / (2 * b) - sqrt(x / b)
                self.assertAlmostEqual(log_actual, log_approx, delta=0.025)


if __name__ == "__main__":
    unittest.main()
