#!/usr/bin/env python3
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check the support coefficient for a scored skew path with L = z e_2."""

import argparse
from math import exp, pi, sqrt
import unittest

import numpy as np


def half_normal_density(x):
    return sqrt(2.0 / pi) * np.exp(-x * x / 2.0)


def support_increment_over_rho(x, y, z, rho):
    """Use the exact two-frequency formula without subtracting close norms."""
    weighted_x = np.sqrt(x * x + rho * z * z)
    original_norm = np.sqrt((x + y) ** 2 + z * z)
    weighted_norm = np.sqrt((weighted_x + y) ** 2 + z * z)
    return z * z * (1.0 + 2.0 * y / (weighted_x + x)) / (
        weighted_norm + original_norm
    )


def quadrature_ratio(log_inverse_rho, order=120):
    """Estimate Delta(rho) / (rho log(1/rho)) by deterministic quadrature."""
    nodes, weights = np.polynomial.legendre.leggauss(order)

    def interval(lower, upper):
        return (
            (lower + upper + (upper - lower) * nodes) / 2.0,
            (upper - lower) * weights / 2.0,
        )

    rho = exp(-log_inverse_rho)
    y, y_weights = interval(0.0, 9.0)
    z, z_weights = interval(0.0, 9.0)
    log_x, log_x_weights = interval(0.0, log_inverse_rho / 2.0 + 45.0)
    x_small = np.exp(-log_x)
    x_large, x_large_weights = interval(1.0, 9.0)
    x = np.concatenate((x_small, x_large))
    x_weights = np.concatenate((log_x_weights * x_small, x_large_weights))
    integrand = support_increment_over_rho(
        x[:, None, None], y[None, :, None], z[None, None, :], rho
    )
    integral = np.einsum(
        "i,j,k,ijk->",
        x_weights * half_normal_density(x),
        y_weights * half_normal_density(y),
        z_weights * half_normal_density(z),
        integrand,
    )
    return integral / log_inverse_rho


def exact_coefficient():
    return 2.0 / (3.0 * pi * sqrt(2.0 * pi))


class SupportCoefficientChecks(unittest.TestCase):
    def test_pointwise_formula_matches_skew_spectrum(self):
        x, y, z, rho = 0.4, 0.7, 1.3, 0.037
        weighted = np.zeros((5, 5))
        weighted[0, 1] = x
        weighted[1, 2] = z
        weighted[2, 3] = y
        weighted[1, 4] = sqrt(rho) * z
        weighted -= weighted.T.copy()
        internal = weighted[:4, :4]
        increment = (
            np.linalg.svd(weighted, compute_uv=False).sum()
            - np.linalg.svd(internal, compute_uv=False).sum()
        ) / 2.0
        stable_increment = rho * support_increment_over_rho(x, y, z, rho)
        self.assertAlmostEqual(increment, stable_increment, places=14)

    def test_gaussian_support_coefficient(self):
        coarse = quadrature_ratio(32.0)
        fine = quadrature_ratio(64.0)
        self.assertGreater(coarse, fine)
        # Extrapolate the leading constant using the observed 1/log correction.
        self.assertAlmostEqual(2.0 * fine - coarse, exact_coefficient(), delta=1e-6)


def print_examples():
    print("Skew path with suppressed coupling, T = log(1/rho)")
    print(f"Predicted coefficient: {exact_coefficient():.10f}")
    print("T       Delta(rho)/(rho T)")
    for log_inverse_rho in (16.0, 32.0, 64.0, 128.0, 256.0):
        print(f"{log_inverse_rho:4.0f}    {quadrature_ratio(log_inverse_rho):.10f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--examples", action="store_true")
    args = parser.parse_args()
    if args.examples:
        print_examples()
    else:
        unittest.main(argv=[__file__], verbosity=2)
