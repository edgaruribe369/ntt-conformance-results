# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe

"""Reproduce the one-coordinate perturbation in the Gaussian limit model."""

from math import cos, fsum, pi, sqrt
from unittest import TestCase


def gap(order):
    beta = 1 / (16 * sqrt(2 * pi))
    radii = (sqrt(1 + cos(2 * pi * k / order) ** 2 / 2) for k in range(order))
    return beta * fsum((radius - 1) ** 2 / radius for radius in radii) / order


class WorkedExampleTests(TestCase):
    def test_quadrature_and_stability_bounds(self):
        coarse, fine = gap(64), gap(128)
        self.assertAlmostEqual(coarse, fine, places=15)
        self.assertAlmostEqual(fine, 0.0004113725771668958, places=15)

        beta = 1 / (16 * sqrt(2 * pi))
        defect = 3 / 32
        self.assertLessEqual(beta * defect / 16, fine)
        self.assertLessEqual(fine, beta * defect / 4)
