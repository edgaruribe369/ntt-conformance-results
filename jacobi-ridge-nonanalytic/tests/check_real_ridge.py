# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Deterministic quadrature for the first Haar-projector ridge correction."""

from math import exp, lgamma, log, pi, sqrt
from unittest import TestCase

import numpy as np
from scipy.special import roots_jacobi, roots_legendre


def first_correction(ambient, rank):
    if rank == 3:
        return 6 * sqrt(pi) * exp(lgamma(ambient / 2) - lgamma((ambient - 3) / 2)) / (ambient - 1)
    if rank == 4:
        return (ambient - 2) * (ambient - 4) / (ambient - 1)
    return 4 * (ambient - rank) * (ambient - 2) / ((rank - 4) * (rank - 2) * (ambient - 1))


def expected_gap(ambient, rank, epsilon, order=64):
    alpha = (rank - 3) / 2
    beta = (ambient - rank - 3) / 2

    # Substitute x=y*z**2 for the smaller ordered eigenvalue x.
    y, y_weights = roots_jacobi(order, beta, 2 * alpha + 2)
    y = ((y + 1) / 2)[:, None]
    y_weights = y_weights[:, None]
    nodes, weights = roots_legendre(order)
    panels = [0.0, sqrt(epsilon)]
    while panels[-1] < 1:
        panels.append(min(1.0, 4 * panels[-1]))

    total, mass = 0.0, 0.0
    for lower, upper in zip(panels[:-1], panels[1:]):
        z = lower + (nodes + 1) * ((upper - lower) / 2)
        x = y * z**2
        jacobi_weight = z**(2 * alpha + 1) * (1 - z**2) * (1 - x)**beta
        quadrature_weight = jacobi_weight * y_weights * weights * ((upper - lower) / 2)
        from_origin = (x + y) / np.sqrt(x * y)
        with_ridge = (x + y + 2 * epsilon) / np.sqrt((x + epsilon) * (y + epsilon))
        # Difference of squared traces avoids subtracting nearly equal traces.
        difference = (epsilon * (y - x)**2 * (x + y + epsilon)
                      / (x * y * (x + epsilon) * (y + epsilon) * (from_origin + with_ridge)))
        total += np.sum(quadrature_weight * difference)
        mass += np.sum(quadrature_weight)
    return total / mass


class HaarJacobiRidgeTests(TestCase):
    def test_ambient_nine_constants_in_three_regimes(self):
        cases = ((3, 1e-12, 3e-4), (4, 1e-100, 0.012), (5, 1e-9, 0.002))
        for rank, epsilon, tolerance in cases:
            scale = {3: sqrt(epsilon), 4: epsilon * log(1 / epsilon), 5: epsilon}[rank]
            coarse = expected_gap(9, rank, epsilon, 48) / scale
            fine = expected_gap(9, rank, epsilon, 80) / scale
            limit = first_correction(9, rank)
            with self.subTest(rank=rank):
                self.assertLess(abs(coarse / fine - 1), 0.001)
                self.assertLess(abs(fine / limit - 1), tolerance)


    def test_rank_five_first_fractional_correction(self):
        epsilon = 1e-10
        deficit = expected_gap(9, 5, epsilon, 80)
        remainder = (deficit - 14 * epsilon / 3) / epsilon**1.5
        self.assertLess(abs(remainder + 175 * pi / 32), 0.001)


if __name__ == "__main__":
    for rank, epsilon in ((3, 1e-12), (4, 1e-100), (5, 1e-9)):
        scale = {3: sqrt(epsilon), 4: epsilon * log(1 / epsilon), 5: epsilon}[rank]
        print(rank, expected_gap(9, rank, epsilon, 80) / scale, first_correction(9, rank))
