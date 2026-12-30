"""Independent deterministic checks of the sparse-deficit conditional tilt.

Copyright (c) 2026 Edgar Uribe
SPDX-License-Identifier: MIT
"""

from math import exp, fsum, lgamma, log, log1p, sqrt
import unittest


def conditional_average(m, q, d, function, panels=6000):
    """Integrate the finite Jacobi trace against its exact conditional kernel."""
    p = m - q
    center = m * (q - 2) / (m - 2)
    support_start = d / (1 + d / m)
    lower = max(support_start, center - 16 * sqrt(q))
    upper = min(m, center + 16 * sqrt(q))
    step = (upper - lower) / panels
    reference = (p - 1) * log1p(-center / m) + (q - 3) * log(center)
    denominator, numerator = [], []
    for j in range(panels + 1):
        v = lower + j * step
        residual = 1 - v / m
        square = v * v - d * d * residual * residual
        if residual <= 0 or square <= 0:
            continue
        density = exp((p - 1) * log1p(-v / m) + (q - 3) / 2 * log(square) - reference)
        weight = density * (1 if j in (0, panels) else 4 if j % 2 else 2)
        denominator.append(weight)
        numerator.append(weight * function(v))
    return fsum(numerator) / fsum(denominator)


def coefficients(m, q, fixed, moving):
    """Return the two exact radial coefficients."""
    p = m - q
    ratio = exp(lgamma(p / 2) - lgamma((p - 1) / 2)
                + lgamma((m - 1) / 2) - lgamma(m / 2))
    common = (1 - 1 / m) * ratio
    return common * (2 * fixed + moving), common * moving * (m - 1) / (p - 1)


def angular_differences(w, points=512):
    """Angular inverse/root means minus one, symmetrized for accuracy."""
    from math import cos, pi

    inverses, roots = [], []
    for j in range(points):
        t = w * cos(2 * pi * j / points)
        root = sqrt(1 + t)
        dr = t / (root + 1)
        roots.append(dr)
        inverses.append(-dr / root)
    return fsum(inverses) / points, fsum(roots) / points


def finite_floor_difference(m, q, d, fixed, moving):
    """Compute the finite estimator minus its balanced-shape value."""
    a, b = coefficients(m, q, fixed, moving)
    center = m * (q - 2) / (m - 2)
    root0 = sqrt(1 - center / m)

    def shifted_radial(v):
        root = sqrt(1 - v / m)
        return ((center - v) / (m * (root + root0))) * (b - a / (root * root0))

    inverse, positive = angular_differences(d / m)

    def angular_part(v):
        root = sqrt(1 - v / m)
        return a * inverse / root + b * positive * root

    return (conditional_average(m, q, d, shifted_radial)
            - conditional_average(m, q, 0, shifted_radial)
            + conditional_average(m, q, d, angular_part))


class SparseDeficitRadialTests(unittest.TestCase):
    def test_exact_trace_recurrence(self):
        m, q, d = 10000, 81, 9 * sqrt(2)
        mean, second = (
            conditional_average(m, q, d, lambda v: (v / (1 - v / m)) ** power)
            for power in (1, 2)
        )
        p = m - q
        self.assertAlmostEqual((p - 2) * second / m,
                               (q - 1) * mean + (m - 3) * d * d / m, places=8)

    def test_trace_shift_at_fixed_normalized_gap(self):
        m, q, t = 20000, 180, 3.0
        actual = (conditional_average(m, q, sqrt(t * q), lambda v: v)
                  - m * (q - 2) / (m - 2))
        self.assertAlmostEqual(actual, t, delta=.06)

    def test_fixed_and_crossover_radial_limits(self):
        m, q, t, moving = 23000, 190, 1.75, .7
        d = sqrt(t * q)
        fixed = .45
        self.assertAlmostEqual(m * finite_floor_difference(m, q, d, fixed, moving),
                               fixed * t, delta=.025)
        kappa = .3
        self.assertAlmostEqual(m * m / q * finite_floor_difference(
            m, q, d, kappa * q / m, moving), (kappa + moving / 8) * t, delta=.025)

    def test_shared_scale_far_from_full_sphere(self):
        fixed, moving, u = .3, .8, 2.2
        for m, p in [(12_000, 6_000), (51_000, 420)]:
            q = m - p
            eta = q / (m * p)
            d = m * sqrt(2 * eta * u)
            scale = 2 * fixed / m + (3 * fixed + moving) * eta / 4
            actual = finite_floor_difference(m, q, d, fixed, moving) / scale
            with self.subTest(m=m, p=p):
                self.assertAlmostEqual(actual, u, delta=.045)

    def test_balanced_center_on_both_sides(self):
        for m, p, fixed, moving in [(12_000, 6_000, .3, .8),
                                    (51_000, 420, .3, .8),
                                    (23_000, 22_810, 0, 1)]:
            q = m - p
            def radial(power):
                return exp(lgamma(p + power) + lgamma(m - 2)
                           - lgamma(p) - lgamma(m - 2 + power))
            a, b = coefficients(m, q, fixed, moving)
            mu = 2 * (1 - 1 / m) * (fixed + moving)
            center = a * radial(-.5) + b * radial(.5)
            scale = 2 * fixed / m + (3 * fixed + moving) * q / (4 * m * p)
            with self.subTest(m=m, p=p):
                self.assertAlmostEqual((mu - center) / scale, 1, delta=.02)


if __name__ == "__main__":
    unittest.main()
