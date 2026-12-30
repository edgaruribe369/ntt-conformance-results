"""Exact covariance and mark checks for the proportional Jacobi score floor."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from math import cos, fsum, pi, sqrt
from unittest import TestCase, main


def closed_covariances(gamma, rho):
    """Return Var(T), Var(H), Cov(T,H) using sums of cosine coefficients."""
    beta = 1 - gamma
    edge_gap = beta - rho
    width_squared = 4 * rho * gamma * beta * (1 - rho)
    root_scale = 2 * beta * (1 - rho)
    root_squared = rho * gamma / (beta * (1 - rho))
    amplitude = 2 * edge_gap**2 / (beta * (1 - rho))
    first_t_over_width = 1 - amplitude / root_scale
    first_h_over_width = -2 * rho / gamma
    second_t = -amplitude * root_squared
    second_h = width_squared / (2 * gamma**2)
    variance_t = (width_squared - 2 * root_scale * amplitude * root_squared
                  + amplitude**2 * root_squared / (1 - root_squared)**2) / 2
    variance_h = width_squared * first_h_over_width**2 / 2 + second_h**2
    covariance = (width_squared * first_t_over_width * first_h_over_width / 2
                  + second_t * second_h)
    return variance_t, variance_h, covariance


def score_floor(gamma, rho):
    """Return r(v-u)/b and r^4 Var(Z)/b^2 at the optimal mark."""
    variance_t, variance_h, cov = closed_covariances(gamma, rho)
    average_radius = rho * (1 - gamma) / gamma
    # The slope is eta/(2 gamma) minus the angular-radius shift.
    eta = average_radius - gamma * cov / variance_t
    linear = (variance_h - cov**2 / variance_t) / 4
    square = variance_t**2 / (8 * gamma**4)
    return eta, linear, square


def spectral_bounds(gamma, rho):
    beta = 1 - gamma
    center = gamma + rho - 2 * gamma * rho
    width = 2 * sqrt(gamma * beta * rho * (1 - rho))
    return center, width


class ProportionalFloorChecks(TestCase):
    def test_exact_balanced_example(self):
        gamma, rho = Fraction(1, 2), Fraction(1, 4)
        self.assertEqual(closed_covariances(gamma, rho),
                         (Fraction(5, 96), Fraction(15, 64), -Fraction(3, 32)))
        eta, linear, square = score_floor(gamma, rho)
        self.assertEqual(eta, Fraction(23, 20))
        self.assertEqual(linear, Fraction(21, 1280))
        self.assertEqual(square, Fraction(25, 4608))
        self.assertEqual(linear + square, Fraction(503, 23040))
        self.assertEqual((linear + square) / rho**4, Fraction(503, 90))

    def test_noncollinearity_and_positive_floor(self):
        for gamma in (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)):
            beta = 1 - gamma
            for rho in (min(gamma, beta) / 4, 3 * min(gamma, beta) / 4):
                variance_t, variance_h, cov = closed_covariances(gamma, rho)
                _, linear, square = score_floor(gamma, rho)
                self.assertGreater(variance_t * variance_h - cov**2, 0)
                self.assertGreater(linear, 0)
                self.assertGreater(square, 0)

    def test_wachter_masses_and_cosine_coefficients(self):
        for gamma, rho in ((0.5, 0.25), (0.6, 0.2), (0.3, 0.1)):
            beta = 1 - gamma
            center, width = spectral_bounds(gamma, rho)
            nodes = [(i + 0.5) * pi / 2048 for i in range(2048)]
            spectrum = [center + width * cos(theta) for theta in nodes]
            # sin^2(theta) is from the square-root density and the Jacobian.
            weights = [(width**2 * (1 - cos(theta)**2)
                        / (2 * rho * value * (1 - value)) / len(nodes))
                       for theta, value in zip(nodes, spectrum)]
            self.assertAlmostEqual(fsum(weights), 1, places=12)
            self.assertAlmostEqual(fsum(w * x * x for w, x in zip(weights, spectrum)),
                                   gamma**2 + gamma * beta * rho, places=12)
            mass = fsum(w * x / (1 - x)**2 for w, x in zip(weights, spectrum))
            expected = gamma * beta * (1 - rho) / (beta - rho)**3
            self.assertAlmostEqual(mass, expected, places=11)
            response = [x - gamma / mass * x / (1 - x) for x in spectrum]
            angular = [x**2 / gamma**2 - 2 * (gamma + rho * beta) * x / gamma**2
                       for x in spectrum]
            t = [2 * fsum(v * cos(k * theta) for v, theta in zip(response, nodes))
                 / len(nodes) for k in range(1, 41)]
            h = [2 * fsum(v * cos(k * theta) for v, theta in zip(angular, nodes))
                 / len(nodes) for k in range(1, 41)]
            for x, y, exact in zip((t, h, t), (t, h, h), closed_covariances(gamma, rho)):
                estimate = fsum(k * a * b / 2 for k, (a, b) in enumerate(zip(x, y), 1))
                self.assertAlmostEqual(estimate, exact, places=12)


if __name__ == "__main__":
    main()
