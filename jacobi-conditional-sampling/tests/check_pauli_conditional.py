"""Deterministic checks of conditional integration for a Pauli score model."""

# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from functools import cache
from math import cos, fsum, pi, sqrt
import unittest


@cache
def quadrature_rule(order):
    """Gauss-Legendre nodes and weights on [0, 1] for even order."""
    if order < 2 or order % 2:
        raise ValueError("quadrature order must be an even integer at least two")
    nodes = []
    for index in range(1, order // 2 + 1):
        node = cos(pi * (index - 0.25) / (order + 0.5))
        for _ in range(15):
            prev, value = 1.0, node
            for degree in range(2, order + 1):
                prev, value = value, ((2 * degree - 1) * node * value
                                       - (degree - 1) * prev) / degree
            derivative = order * (prev - node * value) / (1 - node * node)
            step = value / derivative
            node -= step
            if abs(step) <= 3e-16:
                break
        weight = 1.0 / ((1 - node * node) * derivative * derivative)
        nodes.extend((((1 - node) / 2, weight), ((1 + node) / 2, weight)))
    return tuple(nodes)


def integral(func, order=80):
    return fsum(weight * func(node) for node, weight in quadrature_rule(order))


def j_moments(y, order=80):
    rows = []
    for z, weight in quadrature_rule(order):
        kernel = weight * (1 - z * z) * (1 - y * z * z) ** 1.5
        rows.append((kernel, z * kernel, z * z * kernel))
    return tuple(fsum(column) for column in zip(*rows))


def j_bracket(y, power, cutoff):
    """Enclose the conditional integral up to floating-point rounding."""
    if cutoff < 1:
        raise ValueError("cutoff must include the constant and linear terms")
    coefficient, terms = 1.0, []
    for index in range(cutoff + 1):
        p = power + 2 * index + 1
        terms.append(2 * coefficient * y ** index / (p * (p + 2)))
        coefficient *= (index - 1.5) / (index + 1)
    first_omitted = power + 2 * cutoff + 3
    tail_mass = 2 * (cutoff + 1) * coefficient / 3
    lower = fsum(terms)
    tail_bound = (tail_mass * y ** (cutoff + 1) * 2
                  / (first_omitted * (first_omitted + 2)))
    return lower, lower + tail_bound


def trace_moments(order=80):
    def tau(unit_angle):
        u = cos(pi * unit_angle / 2) ** 2
        return (8 + u) / sqrt(1 + u)

    return integral(tau, order), 15.5 + 49 / sqrt(2), 9 * (1 / sqrt(2) - 0.5)


def pauli_moments(order=80):
    """Return normalizer, mean and second moments preserving or averaging marks."""
    mean_trace, second_trace, second_gap = trace_moments(order)
    terms = []
    for v, weight in quadrature_rule(order):
        y = 1 - v * v
        j0, j1, j2 = j_moments(y, order)
        positive = j2 / j1
        inverse = j0 / j1
        scale = 210 * weight * y * y * v ** 4 * j1
        mean = (positive + inverse) * mean_trace / 2
        second = ((positive + inverse) ** 2 * second_trace / 4
                  + (positive - inverse) ** 2 * second_gap / 8)
        terms.append((scale, scale * mean, scale * second, scale * mean ** 2))
    return tuple(fsum(column) for column in zip(*terms))


class PauliConditionalChecks(unittest.TestCase):
    def test_uniform_one_eigenvalue_benchmark(self):
        mean = integral(lambda z: 2 * z * z + 2)
        self.assertAlmostEqual(mean, 8 / 3, places=13)

    def test_ratio_limits_and_monotonicity(self):
        points = [j_moments(i / 32) for i in range(33)]
        p = [j2 / j1 for j0, j1, j2 in points]
        q = [j0 / j1 for j0, j1, j2 in points]
        self.assertAlmostEqual(p[0], 8 / 15, places=13)
        self.assertAlmostEqual(q[0], 8 / 3, places=13)
        self.assertAlmostEqual(p[-1], 35 * pi / 256, places=10)
        self.assertAlmostEqual(q[-1], 35 * pi / 32, places=10)
        self.assertTrue(all(left > right for left, right in zip(p, p[1:])))
        self.assertTrue(all(left < right for left, right in zip(q, q[1:])))

    def test_integral_series_brackets(self):
        for y in (0, 0.125, 0.5, 0.9, 0.99, 1):
            for power, reference in enumerate(j_moments(y, 200)):
                lo, hi = j_bracket(y, power, 35)
                self.assertLessEqual(lo - 3e-14, reference)
                self.assertLessEqual(reference, hi + 3e-14)
                fine_lo, fine_hi = j_bracket(y, power, 150)
                self.assertLessEqual(fine_hi - fine_lo, hi - lo + 2e-16)

    def test_mean_and_proposal_acceptance(self):
        mass, mean, _, _ = pauli_moments()
        expected = 7 * trace_moments()[0] / 4
        self.assertAlmostEqual(mass, 1, places=13)
        self.assertAlmostEqual(mean, expected, places=13)
        acceptance = 2 * mass / ((105 / 2) * (16 / 315))
        self.assertAlmostEqual(acceptance, 3 / 4, places=13)

    def test_finite_variance_and_angle_reduction(self):
        results = pauli_moments()
        reference = pauli_moments(120)
        for value, ref in zip(results, reference):
            self.assertAlmostEqual(value, ref, places=11)
        _, mean, marked_second, fully_averaged_second = results
        marked_variance = marked_second - mean ** 2
        fully_averaged_variance = fully_averaged_second - mean ** 2
        self.assertGreater(marked_variance, fully_averaged_variance)
        self.assertGreater(fully_averaged_variance, 0)


if __name__ == "__main__":
    unittest.main()
