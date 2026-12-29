# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Closed-form checks for the one-unit-eigenvalue real Jacobi sampling model."""

from math import log, log1p, sqrt
from unittest import TestCase


BASE_MEAN = 8 / 3


def corrected_bias_and_derivative(ridge):
    root = sqrt(1 + ridge)
    power = ridge**1.5
    bias = BASE_MEAN * ridge - 2 * power / (root + 1) - 2 * power / (3 * root)
    slope = (BASE_MEAN - 3 * sqrt(ridge) / (root + 1)
             + power / (root * (root + 1)**2) - sqrt(ridge) / root
             + power / (3 * root**3))
    return bias, slope


def risk_and_derivative(ridge, samples, corrected):
    bias, bias_slope = corrected_bias_and_derivative(ridge)
    mean = BASE_MEAN - 2 * sqrt(ridge) + bias
    mean_slope = -1 / sqrt(ridge) + bias_slope
    log_ratio = log1p(1 / ridge)
    second = (2.5 + 3 * ridge) / (1 + ridge) + (1 + ridge) * log_ratio
    second_slope = 0.5 / (1 + ridge)**2 + log_ratio - 1 / ridge
    if not corrected:
        bias -= 2 * sqrt(ridge)
        bias_slope -= 1 / sqrt(ridge)
    return ((second - mean**2) / samples + bias**2,
            (second_slope - 2 * mean * mean_slope) / samples + 2 * bias * bias_slope)


def truncated_second(ridge, cap):
    target = cap**2 - 2
    # The smaller solution of z + 1/z = cap^2 - 2 without cancellation.
    z = 2 / (target + sqrt((target - 2) * (target + 2)))
    lower = max(0.0, (1 + ridge) * z - ridge)
    if lower >= 1:
        return 0.0
    polynomial = (1 - lower**2) / 2 + (2 + 3 * ridge) * (1 - lower)
    return polynomial / (1 + ridge) + (1 + ridge) * log((1 + ridge) / (lower + ridge))


class UniformRidgeRiskTests(TestCase):
    def test_uniform_risk_at_uncorrected_and_corrected_scales(self):
        samples = 10**20
        uncorrected_constant = log(4) - 65 / 18
        corrected_ratio = 3 / (8 * sqrt(2))
        corrected_constant = -log(corrected_ratio) - 83 / 18 + 0.5
        uncorrected_risk, _ = risk_and_derivative(1 / (4 * samples), samples, False)
        corrected_risk, _ = risk_and_derivative(corrected_ratio / sqrt(samples), samples, True)
        self.assertAlmostEqual(samples * uncorrected_risk - log(samples),
                               uncorrected_constant, delta=0.0001)
        self.assertAlmostEqual(samples * corrected_risk - log(samples) / 2,
                               corrected_constant, delta=0.0001)

    def test_stationary_scales_are_numerically_bracketed(self):
        samples = 10**10
        for corrected in (False, True):
            expected = (3 / (8 * sqrt(2) * sqrt(samples))
                        if corrected else 1 / (4 * samples))
            self.assertLess(risk_and_derivative(0.99 * expected, samples, corrected)[1], 0)
            self.assertGreater(risk_and_derivative(1.01 * expected, samples, corrected)[1], 0)

    def test_truncation_logs_across_crossover(self):
        for ridge in (0.0, 1e-40, 1e-100, 1e-300):
            cap = 1e40
            log_ridge = log(1 / ridge) if ridge else float("inf")
            predicted = min(log_ridge, 2 * log(cap))
            self.assertAlmostEqual(truncated_second(ridge, cap) / predicted, 1, delta=0.03)
