"""Deterministic checks of rank-three Haar phase-grid benchmarks."""

# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from functools import cache
from math import cos, exp, fsum, log, pi, sin, sqrt
import unittest


def phase_observable(angle, a, z, phase, mark):
    """Marked compression trace divided by square root of its determinant."""
    first, second = mark
    angle -= phase
    determinant = a * (sin(angle)**2 + z * z * cos(angle)**2)
    constant = second + a * (first - second)
    return constant / sqrt(determinant) + second * sqrt(determinant)


def phase_grid(function, count, shift=0):
    return fsum(function(shift + pi * j / count) for j in range(count)) / count


def cap_second_moment(log_cap):
    """Exact E[min(X,B)^2] for X=(1+y)/sqrt(y), y uniform on (0,1)."""
    if log_cap < log(2):
        return exp(2 * log_cap)
    inverse_cap_squared = exp(-2 * log_cap)
    correction = (1 + sqrt(1 - 4 * inverse_cap_squared)) / 2
    inverse_root = exp(-log_cap) / correction
    neg_log_root = log_cap + log(correction)
    t_squared = inverse_root**2
    return (2 * neg_log_root + 2 * (1 - t_squared) + (1 - t_squared**2) / 2
            + (1 + t_squared)**2)


def simpson(function, low, high, count):
    step = (high - low) / count
    weighted = fsum(
        (4 if j % 2 else 2) * function(low + step * j)
        for j in range(1, count)
    )
    return step * (function(low) + weighted + function(high)) / 3


def elliptic_from_complement(complement):
    arithmetic, geometric = 1.0, complement
    while abs(arithmetic - geometric) > 6e-16 * arithmetic:
        arithmetic, geometric = ((arithmetic + geometric) / 2,
                                 sqrt(arithmetic * geometric))
    return pi / (2 * arithmetic)


@cache
def inverse_kernel_remainder(delta, panels=256):
    """A(delta) minus log(8/delta) in the shared-line inverse moment."""
    if delta == 0:
        return 0.0

    def remainder(angle):
        complement = delta * sin(angle)
        if complement == 0:
            return 0.0
        return elliptic_from_complement(complement) - log(4 / complement)

    return (2 / pi) * simpson(remainder, 0, pi / 2, panels)


class GridBenchmarkTests(unittest.TestCase):
    def test_clipped_variation_and_grid_error(self):
        models = (
            (.47, .00007, 0, (0, 1), 36),
            (.12, .001, .873, (1, 1), 22),
            (.91, .02, .411, (3.1, .05), 50),
            (.34, .67, 2.217, (0, 2.5), 4),
        )
        fine_grid = 1 << 16
        for a, z, phase, mark, cap in models:
            def clipped(angle):
                return min(cap, phase_observable(angle, a, z, phase, mark))
            values = [clipped(pi * j / fine_grid) for j in range(fine_grid)]
            variation = fsum(abs(values[j] - values[j - 1]) for j in range(fine_grid))
            reference = fsum(values) / fine_grid
            self.assertLessEqual(variation, 4 * cap)
            for count in (1, 3, 7, 16, 29, 64):
                for shift in (0, .31, 1.17):
                    with self.subTest(a=a, z=z, count=count, shift=shift):
                        error = abs(phase_grid(clipped, count, shift) - reference)
                        self.assertLessEqual(error, variation * (1 / count + 1 / fine_grid))

    def test_exact_diagonal_against_quadrature(self):
        for cap in (2.01, 3.0, 9.0, 50.0, 1000.0):
            root = 2 / (cap + sqrt(cap * cap - 4))
            cut = -2 * log(root)
            integral = simpson(lambda t: 1 + 2 * exp(-t) + exp(-2*t), 0, cut, 4096)
            integral += cap * cap * root * root
            self.assertAlmostEqual(cap_second_moment(log(cap)), integral, places=8)

    def test_diagonal_coefficient_and_crossover(self):
        self.assertAlmostEqual(cap_second_moment(log(1e6)) - 2 * log(1e6), 3.5)
        log_n = 100000.0
        for phases, limiting in ((1, 1.), (2*log_n, 1/3), (log_n**2, 0.)):
            scale = 1 + log_n / phases
            log_cap = log_n/2 + log(phases) + log(scale)/2 - log(log_n)/4
            contribution = cap_second_moment(log_cap) / (phases + log_n)
            self.assertAlmostEqual(contribution, limiting, delta=.001)

    def test_marked_haar_edge_constant(self):
        for first, second in ((F(1), F(1)), (F(3, 2), F(1, 5)), (F(0), F(1)), (F(1), F(0))):
            difference = first - second
            coefficient = 2 * second**2 + 2 * second * difference + F(3, 4) * difference**2
            self.assertEqual(coefficient, (3 * first**2 + 2 * first * second + 3 * second**2) / 4)
            regular_terms = 2 * second * (second + F(3, 4) * difference) + second**2 / 2
            self.assertEqual(regular_terms, F(3, 2) * first * second + second**2)

    def test_discrete_logarithmic_energy(self):
        for count in (2, 3, 8, 21, 55, 128):
            energy = fsum(-log(sin(pi * j / count)) for j in range(1, count))
            self.assertAlmostEqual(energy, (count - 1) * log(2) - log(count), places=10)

    def test_inverse_kernel_angle_energy(self):
        def remainder(angle):
            return inverse_kernel_remainder(sin(angle))
        continuum = 2 * log(16) + 2/pi * simpson(remainder, 0, pi, 256)
        last = None
        for count in (8, 16, 32, 64):
            off_diagonal = 2 * fsum(
                log(8 / sin(pi * j / count)) + remainder(pi * j / count)
                for j in range(1, count)
            ) / count
            error = abs(count * (continuum - off_diagonal) - 2*log(count) - 2*log(16))
            self.assertLess(error, .01)
            if last is not None:
                self.assertLess(error, last)
            last = error


if __name__ == "__main__":
    unittest.main()
