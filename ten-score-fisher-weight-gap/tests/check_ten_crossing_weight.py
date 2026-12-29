# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Check the weight-dependent coefficient at the exceptional ten-score crossing."""

import math
import unittest

import numpy as np
from numpy.polynomial.legendre import leggauss


def skew(axis):
    x, y, z = axis
    return np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])


def matrices(t, entries):
    """Return an aligned retained block and the cross rows on the nine cross scores."""
    s = math.sqrt(1 - t * t)
    J = skew((s, 0, t))
    A = skew((0, 0, 1))
    B = A.copy()
    G = np.array(entries).reshape(3, 3)
    unit = np.eye(9).reshape(9, 3, 3)
    commutator = np.column_stack([(A @ x - x @ B).ravel() for x in unit])
    coupling = (J @ G).ravel()
    K = np.zeros((10, 10))
    K[:9, :9] = commutator
    K[:9, 9] = -coupling
    K[9, :9] = coupling
    omitted_a = ((t, 0, -s), (0, 1, 0))
    left = [(-skew(axis) @ G).ravel() for axis in omitted_a]
    right = [(G @ skew(axis)).ravel() for axis in np.eye(3)]
    L = np.zeros((10, 5))
    L[:9] = np.column_stack([*left, *right])
    return K, L, coupling


def local_noise(t, marks):
    """Construct Gaussian noise with first planar coupling and axial coupling zero."""
    u = t * t
    s = math.sqrt(1 - u)
    a, b, x, y, z, cross_radial, g33 = marks
    var = (1 + u) / 2
    # The difference g12-g21 and g32 first obey the planar zero condition.
    diff = math.sqrt(2) * s * z / math.sqrt(1 + u)
    g32 = math.sqrt(2) * t * z / math.sqrt(1 + u)
    g12 = (y + diff) / 2
    g21 = (y - diff) / 2
    # Rotate (g11+g22)/sqrt(2) and g31 along the remaining planar coupling.
    diag_sum = (t * cross_radial + s * b / math.sqrt(2)) / math.sqrt(var)
    g31 = (-s * cross_radial / math.sqrt(2) + t * b) / math.sqrt(var)
    g11 = (diag_sum + a) / math.sqrt(2)
    g22 = (diag_sum - a) / math.sqrt(2)
    return np.array([g11, g12, x, g21, g22, 0, g31, g32, g33])


def trace_term(beta, nodes):
    theta, weights = leggauss(nodes)
    theta = (theta + 1) * math.pi / 4
    u = np.cos(theta) ** 2
    axial = 1 + beta * u
    planar = 1 + beta * (1 - u) / 2
    values = ((4 + 2 * u) * planar + (4 - u) * axial)
    values /= np.sqrt((1 + u) * axial * planar)
    return math.pi * np.dot(weights, values) / 4


class TenCrossingWeightTests(unittest.TestCase):
    def test_kernel_hard_product_and_local_rows(self):
        axial = np.eye(10)[:, 8]
        planar = (np.eye(10)[:, 0] + np.eye(10)[:, 4]) / math.sqrt(2)
        rng = np.random.default_rng(4899)
        for t in (0.08, 0.3, 0.55, 0.82, 0.95):
            for _ in range(6):
                marks = rng.normal(size=7)
                entries = local_noise(t, marks)
                K, L, coupling = matrices(t, entries)
                u = t * t
                planar_skew = (coupling[3] - coupling[1]) / math.sqrt(2)
                np.testing.assert_allclose(K @ axial, 0, atol=1e-13)
                np.testing.assert_allclose(K @ planar, 0, atol=1e-13)
                frequencies = np.linalg.svd(K, compute_uv=False)[::2]
                self.assertAlmostEqual(np.prod(frequencies[:4]), 2 * abs(planar_skew))
                projected = np.vstack([axial, planar]) @ L
                gram = projected @ projected.T
                X, Y, Z = entries[2], entries[6], marks[4]
                expected = np.array(
                    [[X * X + Y * Y + 2 * u * Z * Z / (1 + u), -math.sqrt(2) * X * Y],
                     [-math.sqrt(2) * X * Y, (X * X + Y * Y) / 2
                      + (2 - u) * Z * Z / (1 + u)]]
                )
                np.testing.assert_allclose(gram, expected, atol=1e-13)

    def test_marked_tilt_gram(self):
        axial = np.eye(10)[:, 8]
        planar = (np.eye(10)[:, 0] + np.eye(10)[:, 4]) / math.sqrt(2)
        for t in (0.0, 0.1, 0.56, 0.9, 0.99):
            u = t * t
            gram_mean = np.zeros((2, 2))
            for index, mark in enumerate(np.eye(7)):
                projected = np.vstack([axial, planar]) @ matrices(t, local_noise(t, mark))[1]
                gram_mean += (3 if index == 5 else 1) * (projected @ projected.T)
            expected = np.diag([2 * (2 + u) / (1 + u), (4 - u) / (1 + u)])
            np.testing.assert_allclose(gram_mean, expected, atol=1e-13)

    def test_quadrature_and_absolute_improvement(self):
        relative = trace_term(0, 64) - trace_term(0.75, 64)
        self.assertAlmostEqual(relative, trace_term(0, 32) - trace_term(0.75, 32), places=12)
        self.assertAlmostEqual(relative, 0.1534843252139293)
        improvement = 3 / (32 * math.sqrt(2 * math.pi)) * relative
        self.assertAlmostEqual(improvement, 0.005740442503755007)


if __name__ == "__main__":
    unittest.main()
