# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Independent scalar computations for projector-ridge rank laws."""

import math
import unittest


def ratio(n, d, k):
    value = (
        math.lgamma(n / 2) + math.lgamma((k - d) / 2)
        - math.lgamma(k / 2) - math.lgamma((n - d) / 2)
    )
    return d * (k - 1) / (n - 1) * math.exp(value)


def critical_constant(n, d):
    value = math.lgamma(n / 2) - math.lgamma(d / 2) - math.lgamma((n - d) / 2)
    return d * (d - 1) / (n - 1) * math.exp(value)


def critical_codimension_one(n, epsilon, panels=4096):
    # The d=n-1 compressed eigenvalues are 1 (d-1 copies) and x squared.
    # The coordinate change x=sqrt(epsilon)*sinh(y) cancels the singular radical.
    d = n - 1
    scale = math.sqrt(epsilon)
    end = math.asinh(1 / scale)
    step = end / panels
    terms = []
    for index in range(panels + 1):
        x = scale * math.sinh(index * step)
        smooth = max(0, 1 - x * x) ** (d / 2 - 1)
        coefficient = 1 if index in (0, panels) else 4 if index % 2 else 2
        terms.append(coefficient * (d - 1 + x * x + d * epsilon) * smooth)
    beta = math.gamma(0.5) * math.gamma(d / 2) / math.gamma((d + 1) / 2)
    return 2 * step * math.fsum(terms) / (3 * beta * (1 + epsilon) ** ((d - 1) / 2))


def subcritical_4_3_2(epsilon):
    # After multiplying by the singular-mode sqrt(epsilon), one integrates the
    # trace ratio associated with spectrum {1, Uniform(0,1), 0}.
    high = math.sqrt(1 + epsilon)
    low = math.sqrt(epsilon)
    return (2 * (1 + 2 * epsilon) * (high - low)
            + (2 / 3) * (high**3 - low**3)) / high


class RankTrichotomyTests(unittest.TestCase):
    def test_finite_static_mean_including_forced_unit_eigenvalues(self):
        self.assertAlmostEqual(ratio(10, 3, 4), 64 / 5)
        self.assertAlmostEqual(ratio(6, 4, 5), 128 / 15)

    def test_rank_two_prior_log_constant(self):
        self.assertAlmostEqual(critical_constant(9, 2), 7 / 8)

    def test_critical_codimension_one_quadrature(self):
        expected = 4 / math.pi
        coarse = critical_codimension_one(4, math.exp(-20)) / 20
        fine = critical_codimension_one(4, math.exp(-100)) / 100
        self.assertAlmostEqual(critical_constant(4, 3), expected)
        self.assertLess(abs(fine - expected), abs(coarse - expected))
        self.assertAlmostEqual(fine, expected, delta=0.02)

    def test_subcritical_dual_compression(self):
        expected = 8 / 3
        self.assertAlmostEqual(ratio(4, 2, 3), expected)
        self.assertAlmostEqual(subcritical_4_3_2(1e-12), expected, delta=3e-6)

    def test_supercritical_linear_derivative(self):
        n, d, k = 9, 2, 5
        base = ratio(n, d, k) / (d * (k - 1) / (n - 1))
        r = (k - 1) * (n - d - 2) / ((n - 1) * (k - d - 2))
        derivative = d * base * (2 * d - (d - 1) * (d + 2) * r) / (2 * (d + 1))
        self.assertAlmostEqual(derivative, -14 / 3)


def selberg_half(size, a, b):
    """Selberg normalization at Vandermonde exponent one."""
    return math.exp(math.fsum(
        math.lgamma(a + j / 2) + math.lgamma(b + j / 2)
        + math.lgamma(1 + (j + 1) / 2) - math.lgamma(1.5)
        - math.lgamma(a + b + (size + j - 1) / 2)
        for j in range(size)
    ))


def simplified_edge(n, d, k):
    value = (math.lgamma(n / 2) - math.lgamma((k - d + 1) / 2)
             - math.lgamma(d / 2) - math.lgamma((n - k) / 2))
    return math.sqrt(math.pi) * (d - 1) * k / (n - 1) * math.exp(value)


class EdgeConstantTests(unittest.TestCase):
    def test_simplified_hard_edge_constant_across_projector_geometries(self):
        for n, d, k, expected in ((6, 4, 5, 6), (7, 3, 5, 25 / 2),
                                  (9, 2, 3, 315 * math.pi / 256), (9, 2, 4, 35 / 4)):
            r = min(d, n - k)
            h = d - r
            a = (k - d + 1) / 2
            b = (abs(n - k - d) + 1) / 2
            hard_trace = h if r == 1 else h + (r - 1) * (a + (r - 1) / 2) / (a + b + r - 1.5)
            quotient = r * hard_trace * selberg_half(r - 1, a + 0.5, b) / selberg_half(r, a, b)
            self.assertAlmostEqual(quotient, expected, places=11)
            self.assertAlmostEqual(simplified_edge(n, d, k), expected, places=11)
