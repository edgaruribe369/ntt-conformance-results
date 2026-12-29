"""Independent deterministic checks for the fixed-deficit Schur limits."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import math
import unittest


def simpson(f, a, b, panels=2048):
    step = (b - a) / panels
    odd = math.fsum(f(a + step * j) for j in range(1, panels, 2))
    even = math.fsum(f(a + step * j) for j in range(2, panels, 2))
    return step / 3 * (f(a) + 4 * odd + 2 * even + f(b))


def bessel_k(nu, d):
    return simpson(lambda t: math.exp(-d * math.cosh(t)) * math.cosh(nu * t), 0, 9)


def conditional_moments(deficit, gap):
    if deficit == 1:
        return gap, gap * gap
    nu = (deficit - 2) / 2
    mean = gap * bessel_k(nu + 1, gap) / bessel_k(nu, gap)
    return mean, gap * gap + (deficit - 1) * mean


def finite_trace_moment(m, deficit, gap, power):
    p = m - deficit
    v0 = gap / (1 + gap / m)
    if deficit == 1:
        return (1 - v0 / m) ** power
    a = (deficit - 3) / 2
    zmax = min(12, math.sqrt(m - v0))

    def kernel(z, exponent):
        v = v0 + z * z
        if v >= m:
            return 0.0
        other_root = v + gap / (1 - gap / m)
        return (2 * z ** (2 * a + 1) * other_root**a
                * math.exp((p - 1 + exponent) * math.log1p(-v / m)))

    normalizer = simpson(lambda z: kernel(z, 0), 0, zmax)
    return simpson(lambda z: kernel(z, power), 0, zmax) / normalizer


def finite_estimator(m, deficit, gap, kappa, moving):
    p = m - deficit
    scale = 2 * math.exp(
        math.lgamma((m + 1) / 2) + math.lgamma(p / 2)
        - math.lgamma((m + 2) / 2) - math.lgamma((p - 1) / 2)
    )
    c1 = kappa / m
    a = scale * (c1 + moving / 2)
    b = scale * moving * (m - 1) / (2 * (p - 1))

    def phase(power):
        return (2 / math.pi) * simpson(
            lambda t: (1 + gap / m * math.cos(2 * t))**power,
            0, math.pi / 2, 128,
        )

    return (a * finite_trace_moment(m, deficit, gap, -0.5) * phase(-0.5)
            + b * finite_trace_moment(m, deficit, gap, 0.5) * phase(0.5))


def limit_estimator(deficit, gap, kappa, moving):
    mean, _ = conditional_moments(deficit, gap)
    b = kappa - moving * (deficit + 1) / 4
    return b * (mean - deficit) + 3 * moving / 8 * (gap * gap - 2 * deficit)


class FixedDeficitChecks(unittest.TestCase):
    def test_bessel_conditional_moments(self):
        for deficit in (2, 3, 4):
            a = (deficit - 3) / 2
            for gap in (0.4, 1.4, 3.5):
                def moment(order):
                    return simpson(
                        lambda z: (2 * z ** (2 * a + 1) * (z*z + 2*gap)**a
                                   * (gap + z*z)**order * math.exp(-z*z)),
                        0, 10,
                    )
                expected_first, expected_second = conditional_moments(deficit, gap)
                self.assertAlmostEqual(moment(1) / moment(0), expected_first, places=8)
                self.assertAlmostEqual(moment(2) / moment(0), expected_second, places=8)
                if deficit == 3:
                    self.assertAlmostEqual(expected_first, gap + 1, places=9)

    def test_centered_second_order_against_finite_estimator(self):
        for deficit in (1, 2, 3):
            for gap in (0.5, 2.0, 4.0):
                for kappa in (0.0, 0.8):
                    m = 1500
                    estimator = finite_estimator(m, deficit, gap, kappa, 1)
                    mean = 2 * (m - 1) * (1 + kappa / m) / m
                    finite = m*m * (estimator - mean)
                    limit = limit_estimator(deficit, gap, kappa, 1)
                    self.assertAlmostEqual(finite, limit, delta=0.035)

    def test_polynomial_variance_coefficients(self):
        for deficit, variance in [(1, 25/16), (3, 77/16)]:
            b = -(deficit + 1) / 4
            var_m = deficit - (1 if deficit == 3 else 0)
            var_gap_square = 4 * deficit * (deficit + 4)
            cov = 4 * deficit
            result = b*b*var_m + (3/8)**2 * var_gap_square + 2*b*(3/8)*cov
            self.assertAlmostEqual(result, variance)

    def test_mark_cancellation(self):
        for deficit in (1, 2, 3):
            kappa = (deficit + 1) / 4
            for gap in (0.4, 1.4, 3.5):
                self.assertAlmostEqual(
                    limit_estimator(deficit, gap, kappa, 1),
                    3 / 8 * (gap * gap - 2 * deficit),
                )


if __name__ == "__main__":
    unittest.main()
