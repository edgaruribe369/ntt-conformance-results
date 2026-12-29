"""Checks for the cosine-mark real rank-three benchmark."""

# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import cos, exp, log, pi, sin, sqrt
import unittest

from check_complex_shape import elliptic_from_complement, simpson

PIVOT_MEAN = 8 / (3 * pi)


def rate_scale(phi, epsilon):
    return 2 * PIVOT_MEAN * (1 + epsilon * cos(2 * phi)) / pi


def tail_shift(phi, epsilon):
    return -4 * PIVOT_MEAN * epsilon * cos(2 * phi) / pi


def marked_shape(log_s, phi, epsilon):
    """Evaluate the exact elliptic formula unless its rounding is asymptotic."""
    if log_s < -36:
        return rate_scale(phi, epsilon) * (log(4) - log_s) + tail_shift(phi, epsilon)
    s = exp(log_s)
    m = 1 - s*s
    first, second = elliptic_from_complement(s)
    cosine_term = 0 if m == 0 else 2 * (first - second) / m - first
    return (2 * PIVOT_MEAN / pi) * (first + epsilon * cos(2 * phi) * cosine_term)


def scaled_survival(x, phi, epsilon):
    limit_rate = rate_scale(0, epsilon)
    center = log(4) + (tail_shift(phi, epsilon) - x) / rate_scale(phi, epsilon)
    left, right = min(center - 2, -2), 0.0
    while marked_shape(left, phi, epsilon) < x:
        left *= 2
    for _ in range(52):
        mid = (left + right) / 2
        if marked_shape(mid, phi, epsilon) > x:
            left = mid
        else:
            right = mid
    return exp((left + right) / 2 + x / limit_rate)


class AnisotropicShapeChecks(unittest.TestCase):
    def test_cosine_formula_against_phase_integration(self):
        for s, phi in ((.8, .29), (.7, .0), (.12, .63), (.022, .42)):
            epsilon = .4
            direct = PIVOT_MEAN / pi * simpson(
                lambda h: (1 + epsilon * cos(2 * (phi + h)))
                / sqrt(s*s + (1-s*s) * sin(h)**2),
                -pi/2, pi/2, 8192,
            )
            self.assertAlmostEqual(marked_shape(log(s), phi, epsilon), direct, places=11)

    def test_actual_integrated_tail_laplace_prefactor(self):
        epsilon = .5
        limit_rate = rate_scale(0, epsilon)
        curvature = 8 * PIVOT_MEAN * epsilon / pi
        target = (4 / pi * sqrt(2*pi) * limit_rate / sqrt(curvature)
                  * exp(tail_shift(0, epsilon) / limit_rate))
        ratios = []
        for x in (32, 128):
            scaled = (2 / pi) * sqrt(x) * simpson(
                lambda phi: scaled_survival(x, phi, epsilon), 0, pi/2, 1024,
            )
            ratios.append(scaled / target)
        self.assertLess(abs(ratios[1] - 1), abs(ratios[0] - 1))
        self.assertAlmostEqual(ratios[1], 1, delta=.006)


if __name__ == "__main__":
    unittest.main()
