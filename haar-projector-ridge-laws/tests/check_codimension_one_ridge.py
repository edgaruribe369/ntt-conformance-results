# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Check a three-plane ridge correction with two fixed unit eigenvalues."""

from math import sqrt
from unittest import TestCase

from scipy.integrate import quad


def rank_four_three_plane_deficit(ridge):
    # n=5, d=3, k=4, so the single nonunit eigenvalue is Beta(1, 3/2).
    def transformed(z):
        x = z * z
        root = sqrt(x + ridge)
        # x=z^2 absorbs the singular factor in the difference.
        difference = (2 + x) * ridge / (root * (root + z))
        difference += ridge * (x - 1) * z / ((1 + ridge) * root)
        return 3 * sqrt(1 - x) * difference

    cutoff = sqrt(ridge)
    return sum(quad(transformed, lo, hi, epsabs=1e-12)[0]
               for lo, hi in ((0, cutoff), (cutoff, 1)))


class CodimensionOneRidgeTests(TestCase):
    def test_square_root_correction_for_three_plane(self):
        ridge = 1e-8
        normalized = rank_four_three_plane_deficit(ridge) / sqrt(ridge)
        self.assertAlmostEqual(normalized, 6, delta=0.002)
