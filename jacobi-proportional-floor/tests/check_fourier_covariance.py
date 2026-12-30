"""Independent checks for the proportional real Jacobi variance floor."""

# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from math import cos, fsum, pi, sqrt
import unittest


def moments(gamma, rho):
    beta = 1 - gamma
    b = beta * (1 - rho)
    s = rho * gamma / b
    vx = 2 * gamma**2 * rho**2 * (2 - s)
    cxy = -4 * b * rho**2
    vy = 4 * b**2 * rho**2 * (1 + 2 * s) / gamma**2
    h = rho * beta / gamma
    optimum_slope = h / (2 * gamma) - cxy / (2 * vx)
    normal_variance = (vy - cxy**2 / vx) / 4
    chi_coefficient = vx / (4 * gamma**2)
    return vx, cxy, vy, optimum_slope, normal_variance, chi_coefficient


def numerical_fourier(gamma, rho, entries=80, points=400):
    beta = 1 - gamma
    b = beta * (1 - rho)
    midpoint = gamma + rho - 2 * gamma * rho
    half_width = 2 * sqrt(gamma * beta * rho * (1 - rho))
    m2 = gamma**2 + rho * gamma * beta
    m12 = gamma * b / (beta - rho)**3
    angles = [pi * (i + 0.5) / points for i in range(points)]
    spectrum = [midpoint + half_width * cos(theta) for theta in angles]
    first = [x - gamma * x / ((1 - x) * m12) for x in spectrum]
    second = [x**2 / gamma**2 - 2 * m2 * x / gamma**3 for x in spectrum]

    def coefficient(values, k):
        return fsum(f * cos(k * t) for f, t in zip(values, angles)) / points

    fhat = [coefficient(first, k) for k in range(1, entries + 1)]
    ghat = [coefficient(second, k) for k in range(1, entries + 1)]
    return (
        2 * fsum(k * a * a for k, a in enumerate(fhat, 1)),
        2 * fsum(k * a * d for k, (a, d) in enumerate(zip(fhat, ghat), 1)),
        2 * fsum(k * d * d for k, d in enumerate(ghat, 1)),
    )


class ProportionalFloorChecks(unittest.TestCase):
    def test_closed_covariance_matches_fourier_quadrature(self):
        for gamma, rho in ((F(1, 2), F(1, 4)), (F(2, 5), F(1, 5)),
                           (F(3, 4), F(1, 7))):
            for estimated, exact in zip(numerical_fourier(gamma, rho),
                                        moments(gamma, rho)[:3]):
                self.assertAlmostEqual(estimated, exact, places=11)

    def test_exact_worked_example(self):
        vx, cov, vy, slope, vn, chi = moments(F(1, 2), F(1, 4))
        self.assertEqual((vx, cov, vy), (F(5, 96), F(-3, 32), F(15, 64)))
        self.assertEqual(slope, F(23, 20))
        self.assertEqual((vn, chi), (F(21, 1280), F(5, 96)))
        self.assertEqual(vn + 2 * chi**2, F(503, 23040))
        self.assertEqual((vn + 2 * chi**2) * 64, F(503, 360))

    def test_dilute_limit_and_strict_minimum(self):
        gamma, rho = F(5, 7), F(1, 100000)
        vx, cov, vy, slope, vn, chi = moments(gamma, rho)
        self.assertGreater(vx * vy - cov**2, 0)
        self.assertGreater(vn + 2 * chi**2, 0)
        self.assertAlmostEqual((vn + 2 * chi**2) / rho**3,
                               3 * (1 - gamma) / (2 * gamma), places=4)


if __name__ == "__main__":
    unittest.main()
