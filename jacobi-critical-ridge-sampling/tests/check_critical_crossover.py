# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Exact scalar integrals for the codimension-one critical Haar example."""

from math import cos, exp, log, log1p, pi, sqrt
from unittest import TestCase


def uniform_mean(ridge):
    """Mean with eigenvalues (1,X) and X uniform on (0,1)."""
    upper = 1 + ridge
    return (8 * upper / 3 - 2 * sqrt(ridge * upper)
            - 2 * ridge ** 1.5 / (3 * sqrt(upper)))


def uniform_truncated_second_moment(ridge, cutoff):
    """Second moment after dropping values of the trace ratio above cutoff."""
    upper = 1 + ridge
    if cutoff <= 2:
        return 0.0
    # Solve sqrt(y/upper)+sqrt(upper/y)=cutoff on y<=upper.
    square_root = 2 / (cutoff * (1 + sqrt(1 - (2 / cutoff)**2)))
    lower = max(ridge, upper * square_root**2)
    return (upper * (log1p(ridge) - log(lower))
            + 2 * (upper - lower) + (upper * upper - lower * lower) / (2 * upper))


def uniform_mse_derivative(ridge, samples):
    upper = 1 + ridge
    mean = uniform_mean(ridge)
    first = (8 / 3 - (1 + 2 * ridge) / sqrt(ridge * upper)
             - sqrt(ridge / upper) + (ridge / upper)**1.5 / 3)
    second_moment_derivative = log1p(ridge) - log(ridge) - 1 / ridge + 1 / (2 * upper**2)
    variance_derivative = second_moment_derivative - 2 * mean * first
    return 2 * (mean - 8 / 3) * first + variance_derivative / samples


class CriticalCrossoverTests(TestCase):
    def test_true_variance_logarithm(self):
        for log_inverse in (100, 300):
            ridge = exp(-log_inverse)
            raw = uniform_truncated_second_moment(ridge, 2 / sqrt(ridge))
            self.assertAlmostEqual(raw - log_inverse, 2.5, places=10)
            variance = raw - uniform_mean(ridge)**2
            self.assertAlmostEqual(variance - log_inverse, 2.5 - 64/9, places=10)

    def test_truncated_variance_cutoff(self):
        log_samples = 200.0
        for exponent in (0.4, 1, 2.5):
            log_inverse = exponent * log_samples
            ridge = exp(-log_inverse)
            log_scale = min(log_inverse, log_samples)
            cutoff = sqrt(log_scale) * exp(log_samples / 2)
            raw = uniform_truncated_second_moment(ridge, cutoff)
            actual_cutoff = min(log_inverse, log_samples + log(log_scale))
            self.assertAlmostEqual(raw - actual_cutoff, 2.5, places=9)

    def test_bias_limit_at_log_over_n_ridge(self):
        log_samples = 26.0
        # Use a cancellation-free normalized version of 8/3 - mean(ridge).
        for multiple in (0.25, 1, 3):
            ridge = multiple * log_samples * exp(-log_samples)
            normalized_bias = (2 * sqrt(1 + ridge) - (8 / 3) * sqrt(ridge)
                               + (2 / 3) * ridge / sqrt(1 + ridge))
            normalized_bias *= sqrt(multiple)
            self.assertAlmostEqual(normalized_bias, 2 * sqrt(multiple), delta=1e-4)

    def test_weighted_pauli_tail_constant(self):
        # Haar angle for the eigenvector, independent of the Pauli angle.
        order = 128
        angular_sum = 0.0
        for i in range(order):
            u = cos((i + 0.5) * pi / (2 * order))**2
            weights = ((4 + 2 * u) / sqrt(1 + u), (4 - u) / sqrt(1 + u))
            for j in range(order):
                v_square = cos(2 * pi * (j + 0.5) / order)**2
                directional = weights[0] * v_square + weights[1] * (1 - v_square)
                angular_sum += directional**2
        estimated_constant = (8 / 3) * angular_sum / order**2
        self.assertAlmostEqual(estimated_constant, (53 + 107 * sqrt(2)) / 6,
                               places=11)

    def test_exact_example_mse_optimal_scale(self):
        samples = 10**9
        self.assertLess(uniform_mse_derivative(0.249 / samples, samples), 0)
        self.assertGreater(uniform_mse_derivative(0.251 / samples, samples), 0)
