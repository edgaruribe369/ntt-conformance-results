"""Deterministic tests of the real codimension-one Jacobi pencil."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import asin, exp, fsum, gamma, log, pi, sqrt
import unittest


def integrate(function, end, panels):
    """Composite Simpson quadrature on [0, end] for even panels."""
    step = end / panels
    weighted = fsum((4 if i % 2 else 2) * function(step * i)
                    for i in range(1, panels))
    return step / 3 * (function(0) + weighted + function(end))


def phase_integrals(z):
    """Return 2K/π and 2E/π for complementary parameter z using AGM."""
    arithmetic, geometric = 1.0, z
    correction, weight = (1.0 - z**2) / 2.0, 1.0
    while abs(arithmetic - geometric) > 1e-15 * arithmetic:
        half_difference = (arithmetic - geometric) / 2.0
        correction += weight * half_difference**2
        arithmetic, geometric = (arithmetic + geometric) / 2, sqrt(arithmetic * geometric)
        weight *= 2.0
    return 1.0 / arithmetic, (1.0 - correction) / arithmetic


def beta_cdf_from_sqrt(v):
    """Return P(Beta(3/2, 1/2) ≤ v²), avoiding cancellation near zero."""
    if v >= 0.2:
        return (2 / pi) * (asin(v) - v * sqrt(1 - v**2))
    coeff, terms = 1.0, []
    for j in range(14):
        terms.append(coeff / (2 * j + 3))
        coeff *= v**2 * (2 * j + 1) / (2 * j + 2)
    return (4 / pi) * v**3 * fsum(terms)


def scaled_survival(threshold, first_mark=1.0, panels=8192):
    """Return threshold³ P(Y>threshold) for C=diag(first_mark,1)."""
    def integrand(log_inverse_z):
        z = exp(-log_inverse_z)
        l_value, e_value = phase_integrals(z)
        linear = (first_mark - 1) * l_value + e_value
        if threshold <= l_value + linear:
            return threshold**3 * z
        discriminant = sqrt(threshold**2 - 4 * l_value * linear)
        critical_sqrt_a = 2 * l_value / (threshold + discriminant)
        return threshold**3 * beta_cdf_from_sqrt(critical_sqrt_a) * z

    return integrate(integrand, 44.0, panels)


def complex_product_survival(threshold):
    """Return P((AT)^(-1/2)>threshold), A~Beta(2,2), T~Beta(2,1)."""
    cutoff = threshold**-2
    return cutoff**2 * (-6 * log(cutoff) - 3 + 4 * cutoff)


class RealPencilTailTests(unittest.TestCase):
    def test_complementary_elliptic_cube(self):
        modeled = integrate(lambda s: exp(-s) * phase_integrals(exp(-s))[0]**3, 44, 8192)
        closed = gamma(0.25)**8 / (16 * pi**5)
        self.assertAlmostEqual(modeled, closed, delta=1e-9)

    def test_cubic_tail_with_two_different_marks(self):
        exact = gamma(0.25)**8 / (12 * pi**6)
        for first_mark in (0.0, 1.0):
            coarse = scaled_survival(64, first_mark)
            fine = scaled_survival(1024, first_mark)
            self.assertLess(abs(fine - exact), abs(coarse - exact))
            self.assertAlmostEqual(fine, exact, delta=1e-4)

    def test_cubic_tail_cutoff_quadrature_converges(self):
        coarse = scaled_survival(256, panels=4096)
        fine = scaled_survival(256, panels=8192)
        self.assertAlmostEqual(coarse, fine, delta=2e-9)

    def test_first_axis_mark_elliptic_logarithm(self):
        for exponent in (10.0, 15.0, 20.0):
            l_value, _ = phase_integrals(exp(-exponent))
            self.assertAlmostEqual(l_value, (2 / pi) * (log(4) + exponent), delta=1e-8)

    def test_complex_equal_index_product(self):
        for threshold in (2, 4, 16, 64):
            cutoff = threshold**-2
            marginal = 3 * cutoff**2 - 2 * cutoff**3
            integral = 6 * cutoff**2 * (-log(cutoff) - 1 + cutoff)
            self.assertAlmostEqual(complex_product_survival(threshold), marginal + integral)


if __name__ == "__main__":
    unittest.main()
