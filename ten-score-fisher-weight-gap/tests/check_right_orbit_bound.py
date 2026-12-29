# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Validate the right-rotation moment bound and universal loss separation."""

from fractions import Fraction
from math import comb, pi, sqrt
import unittest

import numpy as np
from numpy.polynomial.legendre import leggauss


def right_haar(rng, samples):
    matrices = rng.standard_normal((samples, 3, 3))
    q, r = np.linalg.qr(matrices)
    q *= np.sign(np.diagonal(r, axis1=-2, axis2=-1))[:, None, :]
    q[:, :, -1] *= np.linalg.det(q)[:, None]
    return q


def angular_lower_bound(order):
    nodes, weights = leggauss(order)
    u = np.cos((nodes + 1) * pi / 4) ** 2
    weights *= pi / 4 * 80 / ((8 + u) * np.sqrt(1 + u))
    slope, offset = 6 * u - 2, -u / 3
    denominator_slope = 5 * (3 * u - 1)

    # Each term is quadratic over positive affine, hence convex.
    low, high = -1 / 6, 1 / 3
    for _ in range(50):
        beta = (low + high) / 2
        q = slope * beta + offset
        denominator = 14 / 3 + denominator_slope * beta
        derivative = np.dot(weights, 2 * slope * q / denominator
                            - denominator_slope * (q / denominator) ** 2)
        if derivative > 0:
            high = beta
        else:
            low = beta
    return 3 / (32 * sqrt(2 * pi)) * np.dot(weights, q**2 / denominator)


class RightOrbitBoundTests(unittest.TestCase):
    def test_exact_right_moments_against_haar_draws(self):
        rng = np.random.default_rng(1762)
        q = right_haar(rng, 80000)
        for matrix in (*rng.standard_normal((4, 3, 3)), np.diag([0, 0, 1])):
            xi, zeta, eta = matrix / np.linalg.norm(matrix)
            x = (q[:, :, 2] @ eta) ** 2
            y = (q[:, :, 0] @ xi + q[:, :, 1] @ zeta) ** 2 / 2
            a, b, c = eta @ eta, xi @ xi, zeta @ zeta
            expected = (
                a**2 / 5,
                (b**2 + c**2 + 4 * b * c - 2 * (xi @ zeta) ** 2) / 20,
                (2 * a * (b + c) - (eta @ xi) ** 2 - (eta @ zeta) ** 2) / 30,
            )
            np.testing.assert_allclose(
                [np.mean(x**2), np.mean(y**2), np.mean(x * y)],
                expected, rtol=0, atol=0.0025,
            )
            self.assertLessEqual(expected[0] + expected[1] + 2 * expected[2], 0.2 + 1e-15)

    def test_closed_form_gap_moments(self):
        def expectation(polynomial):
            return sum(Fraction(coefficient * comb(2 * k, k), 4**k)
                       for k, coefficient in enumerate(polynomial))

        h = np.array([Fraction(-5, 4), Fraction(1)])
        g = np.array([Fraction(8), Fraction(5), Fraction(1, 2)])
        for beta in (Fraction(-1, 6), Fraction(0), Fraction(1, 3)):
            mismatch = np.array([-2 * beta, 6 * beta - Fraction(1, 3)])
            correction = np.array([Fraction(14, 3) - 5 * beta, 15 * beta])
            self.assertEqual(expectation(np.convolve(h, mismatch)), Fraction(1, 12))
            denominator = np.convolve(np.convolve(h, h), np.convolve(g, correction))
            self.assertEqual(expectation(denominator), (45304 - 10155 * beta) / 1536)
        self.assertEqual((45304 + 10155 * Fraction(1, 6)) / 1536,
                         Fraction(31331, 1024))

    def test_universal_lower_bound_quadrature(self):
        coarse, fine = (angular_lower_bound(order) for order in (32, 64))
        self.assertAlmostEqual(coarse, fine, places=14)
        self.assertAlmostEqual(fine, 0.00114200576397977, places=13)
        simple = 3 / (32 * sqrt(2 * pi)) * 2560 * pi / 281979
        self.assertLess(simple, fine)


if __name__ == "__main__":
    unittest.main()
