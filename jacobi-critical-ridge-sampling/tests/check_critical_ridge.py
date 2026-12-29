# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Exact-moment and seeded sampling checks for the codimension-one real model.

A rank-three real Haar projector compressed onto a two-frame in ambient
dimension four has eigenvalues (1, X), with X uniform on (0, 1).
"""

import argparse
from math import exp, log, log1p, sqrt
from unittest import TestCase


BASELINE = 8 / 3
VARIANCE_FINITE_PART = -83 / 18


def ridge_bias(ridge):
    """E Y_ridge - E Y_0, evaluated without subtracting nearly equal means."""
    return ((8 / 3) * ridge - 2 * sqrt(ridge * (1 + ridge))
            - (2 / 3) * ridge * sqrt(ridge / (1 + ridge)))


def ridge_value(x, ridge):
    root = sqrt((x + ridge) / (1 + ridge))
    return root + 1 / root


def ridge_mean(ridge):
    return BASELINE + ridge_bias(ridge)


def ridge_variance(ridge):
    upper = 1 + ridge
    square_mean = 2 + (ridge + 0.5) / upper + upper * (log1p(ridge) - log(ridge))
    return square_mean - ridge_mean(ridge)**2


def cutoff_z(ridge, cutoff):
    """Smallest x+ridge such that Y_ridge(x) is at most cutoff (>2)."""
    # Rationalized small root of u + 1/u = cutoff, with u in (0, 1).
    root = (2 / cutoff) / (1 + sqrt(1 - (2 / cutoff)**2))
    return max(ridge, (1 + ridge) * root**2)


def truncated_moments(ridge, cutoff):
    """Return the mass, first and second moments on {Y_ridge <= cutoff}."""
    upper = 1 + ridge
    lower = cutoff_z(ridge, cutoff)
    lower_ratio = lower / upper
    root = sqrt(lower_ratio)
    mass = upper - lower
    first = upper * ((2 / 3) * (1 - lower_ratio * root) + 2 * (1 - root))
    square = mass * ((1 + lower_ratio) / 2 + 2) + upper * (log(upper) - log(lower))
    return mass, first, square


def truncated_centered_second(ridge, cutoff):
    mass, first, square = truncated_moments(ridge, cutoff)
    mean = ridge_mean(ridge)
    return square - 2 * mean * first + mean**2 * mass


def truncated_regime(log_samples, exponent):
    """Exact variance and Lindeberg diagnostics, in units of the crossover log."""
    ridge = exp(-exponent * log_samples) if exponent is not None else 0.0
    effective_log = min(exponent, 1.0) * log_samples if exponent is not None else log_samples
    cutoff = exp((log_samples + log(effective_log)) / 2)
    variance = truncated_centered_second(ridge, cutoff) / effective_log
    inner = truncated_centered_second(ridge, cutoff / 4) / effective_log
    deletion_probability_bound = exp(log_samples) * max(0, cutoff_z(ridge, cutoff) - ridge)
    return variance, variance - inner, deletion_probability_bound


class CriticalRidgeChecks(TestCase):
    def test_exact_formulas_against_quadrature(self):
        from scipy.integrate import quad

        ridge = 0.0125
        value = lambda x: ridge_value(x, ridge)
        mean = quad(value, 0, 1)[0]
        square = quad(lambda x: value(x)**2, 0, 1)[0]
        self.assertAlmostEqual(ridge_mean(ridge), mean, places=12)
        self.assertAlmostEqual(ridge_variance(ridge), square - mean**2, places=12)

        cutoff = 3.25
        lower_x = cutoff_z(ridge, cutoff) - ridge
        result = truncated_moments(ridge, cutoff)
        self.assertAlmostEqual(value(lower_x), cutoff, places=12)
        self.assertAlmostEqual(result[0], 1 - lower_x, places=12)
        self.assertAlmostEqual(result[1], quad(value, lower_x, 1)[0], places=12)
        self.assertAlmostEqual(result[2], quad(lambda x: value(x)**2, lower_x, 1)[0], places=12)

    def test_variance_finite_part_and_square_root_bias(self):
        ridge = 1e-16
        self.assertAlmostEqual(ridge_variance(ridge) - log(1 / ridge),
                               VARIANCE_FINITE_PART, places=6)
        self.assertAlmostEqual(ridge_bias(ridge) / sqrt(ridge), -2, places=6)

    def test_truncation_crossover_and_lindeberg_band(self):
        for exponent in (0.25, 0.6, 1.0, 1.5, 2.0, None):
            with self.subTest(exponent=exponent):
                wide = truncated_regime(300.0, exponent)
                tight = truncated_regime(60.0, exponent)
                self.assertLess(abs(wide[0] - 1), abs(tight[0] - 1))
                self.assertAlmostEqual(wide[0], 1.0, delta=0.065)
                self.assertGreaterEqual(wide[1], 0.0)
                self.assertLessEqual(wide[1], 0.055)
                self.assertLess(wide[2], 0.004)

    def test_critical_ridge_bias_under_sampling_normalization(self):
        log_samples = 100
        samples = exp(log_samples)
        for c in (0.125, 0.5, 2.0):
            ridge = c * log_samples / samples
            scaled = sqrt(samples / log_samples) * ridge_bias(ridge)
            self.assertAlmostEqual(scaled, -2 * sqrt(c), places=11)


    def test_coupled_square_root_bias_correction(self):
        ridge = 1e-12
        corrected_bias = 2 * ridge_bias(ridge) - ridge_bias(4 * ridge)
        self.assertAlmostEqual(corrected_bias / ridge, -16 / 3, places=4)


    def test_coupled_difference_second_moment(self):
        from scipy.integrate import quad

        def second_moment(ridge):
            second_ridge = 4 * ridge

            def integrand(x):
                first_product = (1 + ridge) * (x + ridge)
                second_product = (1 + second_ridge) * (x + second_ridge)
                square_difference = (1 - x)**2 * (second_ridge - ridge)
                square_difference *= (1 + x + ridge + second_ridge)
                denominator = first_product * second_product
                denominator *= ridge_value(x, ridge) + ridge_value(x, second_ridge)
                return (square_difference / denominator)**2

            panels = [0.0, ridge]
            while panels[-1] < 1:
                panels.append(min(1.0, 4 * panels[-1]))
            return sum(quad(integrand, lo, hi, epsabs=1e-12)[0]
                       for lo, hi in zip(panels, panels[1:]))

        limit = 4 * log(3) - 6 * log(2)
        coarse, fine = (second_moment(ridge) for ridge in (1e-3, 1e-7))
        self.assertLess(abs(fine - limit), abs(coarse - limit))
        self.assertAlmostEqual(fine, limit, delta=1e-5)


def simulate(samples, repetitions, seed):
    import numpy as np

    generator = np.random.default_rng(seed)
    regimes = (
        ("ridge above sample extremes", samples**-0.5),
        ("critical bias scale", log(samples) / samples),
        ("ridge below sample extremes", samples**-2),
        ("unregularized", 0.0),
    )
    results = {label: [] for label, _ in regimes}
    for lower in range(0, repetitions, 32):
        batch = min(32, repetitions - lower)
        x = generator.random((batch, samples))
        for label, ridge in regimes:
            root = np.sqrt((x + ridge) / (1 + ridge))
            effective_log = min(log(1 / ridge), log(samples)) if ridge else log(samples)
            normalized = ((root + 1 / root).mean(axis=1) - ridge_mean(ridge))
            normalized *= sqrt(samples / effective_log)
            results[label].extend(normalized.tolist())
    for label, ridge in regimes:
        q = np.quantile(results[label], (0.1, 0.5, 0.9))
        print(f"{label}: ridge={ridge:.6g}, q10={q[0]:.4f}, q50={q[1]:.4f}, q90={q[2]:.4f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, default=32768)
    parser.add_argument("--repetitions", type=int, default=512)
    parser.add_argument("--seed", type=int, default=20261229)
    options = parser.parse_args()
    simulate(options.samples, options.repetitions, options.seed)
