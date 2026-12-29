"""Deterministic benchmarks for real fixed-deficit moving-sphere conditioning."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import cosh, exp, fsum, lgamma, log1p, sqrt
import unittest


def simpson(fn, left, right, panels=1024):
    step = (right - left) / panels
    return step / 3 * (
        fn(left) + fn(right)
        + fsum((4 if k % 2 else 2) * fn(left + k * step) for k in range(1, panels))
    )


def elliptic_pair(s):
    """Normalized inverse/root angular means with complementary modulus s."""
    arithmetic, geometric = 1.0, s
    correction, weight = (1 - s * s) / 2, 1.0
    while arithmetic - geometric > 1e-15 * arithmetic:
        correction += weight * ((arithmetic - geometric) / 2) ** 2
        arithmetic, geometric = (arithmetic + geometric) / 2, sqrt(arithmetic * geometric)
        weight *= 2
    return 1 / arithmetic, (1 - correction) / arithmetic


def schur_coefficients(m, p, common, moving):
    scale = exp(
        lgamma((m + 1) / 2) - lgamma((m + 2) / 2)
        + lgamma(p / 2) - lgamma((p - 1) / 2)
    )
    return (2 * common + moving) * scale, moving * scale * (m - 1) / (p - 1)


def q3_estimator(m, gap, common, moving):
    p = m - 3
    s = sqrt((m - gap) / (m + gap))
    first, second = schur_coefficients(m, p, common, moving)
    angular_inverse, angular_root = elliptic_pair(s)
    # The remaining larger eigenvalue is independent Beta(p,1) at q=3.
    return (
        first * p / (p - 0.5) * angular_inverse
        + second * p / (p + 0.5) * angular_root
    )


def q3_gap_density(m, gap):
    """Density from s squared ~ Beta((p-1)/2,2)."""
    p = m - 3
    a = (p - 1) / 2
    t = (m - gap) / (m + gap)
    return a * (a + 1) * t ** (a - 1) * (1 - t) * 2 * m / (m + gap) ** 2


def q2_conditional_mean(m, gap, power):
    """Condition on the original eigenvalue ratio. Remove the moving endpoint."""
    lower = gap / (1 + gap / m)
    negative_root = gap / (1 - gap / m)
    p = m - 2

    def density(u, k):
        v = lower + u * u
        if v >= m:
            return 0.0
        return v**k * exp((p - 1) * log1p(-v / m)) / sqrt(v + negative_root)

    upper = min(sqrt(m - lower), 10)
    return simpson(lambda u: density(u, power), 0, upper) / simpson(
        lambda u: density(u, 0), 0, upper
    )


def q2_bessel_mean(gap, power):
    """Conditional moment of the Wishart half-trace at fixed half-gap."""
    def angular(k):
        return simpson(lambda u: (gap * cosh(u))**k * exp(-gap * cosh(u)), 0, 14)
    return angular(power) / angular(0)


def odd_deficit_trace_mean(codimension, gap):
    # M_1=gap, then K recurrence gives M_q=q-2+gap^2/M_(q-2).
    mean = gap
    for q in range(3, codimension + 1, 2):
        mean = q - 2 + gap**2 / mean
    return mean


class FixedDeficitTests(unittest.TestCase):
    def test_sequential_large_deficit_matching(self):
        for u in (0.25, 2.0, 5.0):
            errors = [
                abs(odd_deficit_trace_mean(q, sqrt(q * u)) - q - (u - 2))
                for q in (31, 501)
            ]
            self.assertLess(errors[1], errors[0])
            self.assertLess(errors[1], 0.02)


    def test_q2_bessel_ratio_and_quadratic_moment(self):
        for gap in (0.2, 1.0, 3.0):
            first = q2_bessel_mean(gap, 1)
            second = q2_bessel_mean(gap, 2)
            self.assertAlmostEqual(second, gap**2 + first, places=10)
            self.assertAlmostEqual(q2_conditional_mean(5000, gap, 1), first, delta=0.004)
            self.assertAlmostEqual(q2_conditional_mean(5000, gap, 2), second, delta=0.04)

    def test_q3_first_and_second_order_centering(self):
        m = 2000
        for gap in (0.5, 2.0, 3.0):
            mu = 4 * (m - 1) / m
            first = m * (q3_estimator(m, gap, 1, 1) - mu)
            self.assertAlmostEqual(first, gap - 2, delta=0.007)
            kappa = 1.25
            mu = 2 * (m - 1) / m * (1 + kappa / m)
            second = m * m * (q3_estimator(m, gap, kappa / m, 1) - mu)
            expected = (kappa - 1) * (gap - 2) + 3 * (gap**2 - 6) / 8
            self.assertAlmostEqual(second, expected, delta=0.025)

    def test_q3_gap_and_variance_limit(self):
        m = 2000
        mu = 2 * (m - 1) / m

        def value(gap):
            return m * m * (q3_estimator(m, gap, 0, 1) - mu)

        mean = simpson(lambda g: q3_gap_density(m, g) * value(g), 0, 45)
        variance = simpson(lambda g: q3_gap_density(m, g) * value(g) ** 2, 0, 45)
        self.assertAlmostEqual(mean, 0, delta=3e-4)
        self.assertAlmostEqual(variance, 77 / 16, delta=0.07)


if __name__ == "__main__":
    unittest.main()
