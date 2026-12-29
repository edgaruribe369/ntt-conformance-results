# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Deterministic Jacobi quadrature for the Haar-compressed trace ratio."""

from math import ceil, exp, log, pi, sqrt
from unittest import TestCase

import numpy as np
from scipy.special import beta, gammaln, roots_jacobi, roots_legendre


def beta_rule(order, a, b):
    """Positive rule for the unnormalized x**a * (1-x)**b weight."""
    nodes, weights = roots_jacobi(order, b, a)
    return (nodes + 1) / 2, weights / 2 ** (a + b + 1)


def selberg_two(a, b, g):
    """Two-variable Selberg integral with endpoint parameters a,b."""
    log_integral = 0.0
    for j in range(2):
        log_integral += (gammaln(a + j * g) + gammaln(b + j * g)
                         + gammaln(1 + (j + 1) * g)
                         - gammaln(a + b + (1 + j) * g) - gammaln(1 + g))
    return exp(log_integral)


def jacobi_normalizer(rank, ambient=9):
    a = (rank - 3) / 2
    b = (ambient - rank - 3) / 2
    return 2 / selberg_two(a + 1, b + 1, 0.5)


def radial_panels(epsilon, order):
    """Composite rule centered on the smallest-eigenvalue endpoint."""
    depth = max(1, ceil(-log(sqrt(epsilon) / 10) / log(2)))
    boundaries = np.r_[0, 2.0 ** np.arange(-depth, 1)]
    nodes, weights = roots_legendre(order)
    mids = (boundaries[1:] + boundaries[:-1]) / 2
    half_widths = np.diff(boundaries) / 2
    return ((mids[:, None] + half_widths[:, None] * nodes).ravel(),
            (half_widths[:, None] * weights).ravel())


def integrate(rank, epsilon, mode, order=72, radial_order=16, ambient=9):
    """Integrate the positive trace or its cancellation-free boundary deficit."""
    a = (rank - 3) / 2
    b = (ambient - rank - 3) / 2
    y, yw = beta_rule(order, 2 * a + 2, b)
    r, rw = radial_panels(epsilon, radial_order)
    x = y[:, None] * r[None, :] ** 2
    y = y[:, None]
    density = (2 * r[None, :] ** (2 * a + 1) * (1 - r[None, :] ** 2)
               * (1 - x) ** b)
    trace = np.sqrt((y + epsilon) / (x + epsilon))
    trace += 1 / trace
    if mode == "deficit":
        unregularized = np.sqrt(y / x)
        unregularized += 1 / unregularized
        # The difference of squares is exact before division by the sum.
        values = ((y - x) ** 2 * epsilon * (x + y + epsilon)
                  / (x * y * (x + epsilon) * (y + epsilon)
                     * (unregularized + trace)))
    elif mode == "trace":
        values = trace
    elif mode == "boundary":
        ratio = np.sqrt(y / x)
        values = ratio + 1 / ratio
    elif mode == "normalization":
        values = 1
    else:
        raise ValueError(f"Unknown integration mode: {mode}")
    return jacobi_normalizer(rank, ambient) * float(yw @ ((density * values) @ rw))


def predicted_constant(rank, ambient=9):
    a = (rank - 3) / 2
    b = (ambient - rank - 3) / 2
    normalizer = jacobi_normalizer(rank, ambient)
    if rank < 5:
        factor = {2: 1, 3: 2, 4: 0.5}[rank]
        return factor * normalizer * beta(a + 2.5, b + 1)
    return normalizer * selberg_two(a - 0.5, b + 1, 1.5) / 4


def scaled_value(rank, log_inverse_ridge, order=72, radial_order=16):
    epsilon = exp(-log_inverse_ridge)
    if rank == 2:
        return integrate(rank, epsilon, "trace", order, radial_order) / log_inverse_ridge
    deficit = integrate(rank, epsilon, "deficit", order, radial_order)
    scale = {3: sqrt(epsilon), 4: epsilon * log_inverse_ridge, 5: epsilon}[rank]
    return deficit / scale


class HaarRidgeValidationTests(TestCase):
    def test_normalization_and_unregularized_expectation(self):
        for rank in range(2, 6):
            self.assertAlmostEqual(integrate(rank, 1e-6, "normalization"), 1, places=8)
            if rank >= 3:
                expected = 7 * (rank - 1) / (4 * (rank - 2))
                self.assertAlmostEqual(integrate(rank, 1e-6, "boundary"), expected, places=8)

    def test_nine_dimensional_constants(self):
        self.assertAlmostEqual(predicted_constant(2), 7 / 8)
        self.assertAlmostEqual(predicted_constant(3), 315 * pi / 128)
        self.assertAlmostEqual(predicted_constant(4), 35 / 8)
        self.assertAlmostEqual(predicted_constant(5), 14 / 3)

    def test_ridge_asymptotics_and_quadrature_refinement(self):
        for rank, log_ridge, relative_tolerance in (
            (2, 160, 0.03), (3, 24, 0.0001), (4, 160, 0.04), (5, 24, 0.001),
        ):
            with self.subTest(rank=rank):
                estimate = scaled_value(rank, log_ridge)
                refined = scaled_value(rank, log_ridge, order=104, radial_order=24)
                expected = predicted_constant(rank)
                self.assertLess(abs(estimate / refined - 1), 1e-7)
                self.assertLess(abs(refined / expected - 1), relative_tolerance)


if __name__ == "__main__":
    for k, powers in ((2, (40, 80, 160)), (3, (12, 18, 24)),
                      (4, (40, 80, 160)), (5, (12, 18, 24))):
        values = [scaled_value(k, t) for t in powers]
        print(f"k={k}, log ridges={powers}, scaled estimates={values}, "
              f"exact limit={predicted_constant(k):.12g}")
