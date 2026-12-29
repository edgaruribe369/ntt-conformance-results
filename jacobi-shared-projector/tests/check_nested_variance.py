"""Exact beta integrals and truncation checks for the nested limit."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import exp, gamma, log, pi, sqrt
import unittest


def beta(a, b):
    return gamma(a) * gamma(b) / gamma(a + b)


def cdf_projection(t):
    """CDF of Beta(1, 1/2), evaluated stably near zero."""
    return t / (1 + sqrt(1 - t))


def variance_at_cutoff(log_cutoff, phase_count, log_sample_count):
    """Exact conditional moments for a two-point scale times a Pareto draw."""
    if log_cutoff < log(2):
        raise ValueError("cutoff must exceed both outer scales")
    inv_cutoff = exp(-log_cutoff)
    conditional_mean = [2 * v * (1 - v * inv_cutoff) for v in (1, 2)]
    conditional_second = [2 * v * v * (log_cutoff - log(v)) for v in (1, 2)]
    phase_noise = sum(var - mu * mu for var, mu in zip(conditional_second, conditional_mean)) / 2
    outer_noise = (conditional_mean[1] - conditional_mean[0]) ** 2 / 4
    return (phase_count * outer_noise + phase_noise) / (phase_count + log_sample_count)


class NestedVarianceTests(unittest.TestCase):
    def test_complementary_planes(self):
        mixed = 2 * beta(.5, .5) + beta(1.5, .5) - beta(2.5, .5)
        self.assertAlmostEqual(mixed, 17 * pi / 8)
        self.assertLess(mixed - (8 / 3) ** 2, 0)

    def test_nested_beta_moments(self):
        inverse_radius = beta(.5, .5) / beta(1, .5)
        mean_root_a = beta(2, .5) / beta(1.5, .5)
        mean_a = beta(2.5, .5) / beta(1.5, .5)
        self.assertAlmostEqual(inverse_radius, pi / 2)
        self.assertAlmostEqual(inverse_radius * mean_root_a, 4 / 3)
        self.assertAlmostEqual(inverse_radius**2 * (mean_a - mean_root_a**2),
                               3 * pi**2 / 16 - 16 / 9)
        self.assertAlmostEqual(mean_a * cdf_projection(1e-8) / 1e-8, 3 / 8, places=8)

    def test_three_nested_variance_regimes(self):
        log_n = 100_000.0
        for phase_count, limit in [(1, 2.5), (2 * log_n, 1.5), (log_n**2, 1.0)]:
            scale = 1 + log_n / phase_count
            log_cutoff = log_n / 2 + log(phase_count) + log(scale) / 2 - log(log_n) / 4
            self.assertAlmostEqual(variance_at_cutoff(log_cutoff, phase_count, log_n),
                                   limit, delta=0.001)


if __name__ == "__main__":
    unittest.main()
