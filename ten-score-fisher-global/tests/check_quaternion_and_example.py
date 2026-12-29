# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Independent quaternion certificate and an outside-region metrology example."""

from fractions import Fraction
from itertools import product
from math import prod
import unittest


def sphere_moment(exponents):
    """Integrate a monomial over the uniform unit 3-sphere."""
    if any(power % 2 for power in exponents):
        return Fraction(0)
    half_degrees = tuple(power // 2 for power in exponents)
    numerator = prod(prod(range(1, 2 * order, 2)) for order in half_degrees)
    denominator = prod(4 + 2 * step for step in range(sum(half_degrees)))
    return Fraction(numerator, denominator)


def add(left, right):
    return tuple(a + b for a, b in zip(left, right))


def multiplier_moment(exponents):
    """Integrate a monomial against R33 squared in quaternion coordinates."""
    polar_sign = (1, -1, -1, 1)
    return sum(
        polar_sign[i] * polar_sign[j]
        * sphere_moment(add(exponents, tuple(2 * ((k == i) + (k == j)) for k in range(4))))
        for i in range(4) for j in range(4)
    )


def diffusion_blocks():
    degrees = tuple(e for e in product(range(5), repeat=4) if sum(e) == 4)
    parity_classes = {}
    for exponent in degrees:
        parity = tuple(power % 2 for power in exponent)
        parity_classes.setdefault(parity, []).append(exponent)
    for basis in parity_classes.values():
        yield [
            [Fraction(3, 4) * sphere_moment(add(a, b)) - multiplier_moment(add(a, b))
             for b in basis]
            for a in basis
        ]


def ldl_pivots(matrix):
    pivots = []
    for i in range(len(matrix)):
        pivot = matrix[i][i]
        pivots.append(pivot)
        if pivot <= 0:
            raise ValueError("Expected positive pivots")
        for j in range(i + 1, len(matrix)):
            for k in range(i + 1, len(matrix)):
                matrix[j][k] -= matrix[j][i] * matrix[i][k] / pivot
    return pivots


class QuaternionMultiplierTests(unittest.TestCase):
    def test_exact_coordinate_squared_multiplier(self):
        matrices = list(diffusion_blocks())
        self.assertEqual(sorted(map(len, matrices)), [1, 4, 4, 4, 4, 4, 4, 10])
        self.assertTrue(all(pivot > 0 for matrix in matrices for pivot in ldl_pivots(matrix)))


def outside_region_trace(order, gamma=0.7519721817343457):
    """Evaluate the trace for a trace-nine 4/5 rank-one update along j⊗j."""
    import numpy as np

    unit_nodes, weights = np.polynomial.legendre.leggauss(order)
    theta = (unit_nodes + 1) * np.pi / 4
    angles = 2 * np.pi * np.arange(2 * order) / (2 * order)
    right_height_sq = unit_nodes[:, None] ** 2
    right_transverse_sq = (1 - right_height_sq) * np.cos(angles)[None, :] ** 2
    adjusted = []
    for polar_angle in theta:
        u = np.cos(polar_angle) ** 2
        axial = (1 + gamma * u) / (1 + gamma / 3)
        planar = (1 + gamma * (1 - u) / 2) / (1 + gamma / 3)
        x_square = u * right_height_sq
        y_square = (1 - u) * right_transverse_sq / 2
        a = axial / 5 + 36 * x_square / 5
        b = planar / 5 + 36 * y_square / 5
        determinant = (axial * planar + 36 * (planar * x_square + axial * y_square)) / 25
        numerator = (4 + 2 * u) * b + (4 - u) * a
        adjusted.append(weights @ np.mean(numerator / np.sqrt((1 + u) * determinant), axis=1) / 2)
    return np.pi / 4 * (weights @ adjusted)


class DenseExampleTests(unittest.TestCase):
    def test_trace_nine_weight_beyond_previous_region(self):
        gamma = 0.7519721817343457
        axial_eigenvalue = (1 + gamma) / (1 + gamma / 3) / 5
        trace_sum = 36 / 5 + axial_eigenvalue * (1 + 8 / 11)
        self.assertGreater(trace_sum, 7)
        self.assertAlmostEqual(trace_sum, 7.683926898474723, places=12)
        coarse, fine = (outside_region_trace(order) for order in (48, 80))
        self.assertAlmostEqual(coarse, fine, places=7)
        self.assertAlmostEqual(fine, 17.596886545504628, places=11)


class FourierMultiplierTests(unittest.TestCase):
    def test_reduced_fourier_blocks_by_exact_ldl(self):
        from math import comb

        def moment(k, m, n):
            return sum(
                Fraction(comb(m, i) * comb(n, j) * (-1) ** j, 1 + k + i + j)
                for i in range(m + 1) for j in range(n + 1) if (i + j + k) % 2 == 0
            )

        cases = [
            (0, 0, (Fraction(5, 12), Fraction(1, 48), Fraction(1, 42000))),
            (2, 0, (Fraction(7, 15), Fraction(1, 60))),
            (1, 1, (Fraction(11, 30), Fraction(11, 700))),
            (4, 0, (Fraction(76, 105),)),
            (3, 1, (Fraction(43, 105),)),
            (2, 2, (Fraction(34, 105),)),
        ]
        for m, n, principal_minors in cases:
            size = len(principal_minors)
            matrix = [
                [Fraction(3, 4) * moment(i + j, m, n) - moment(i + j + 2, m, n)
                 for j in range(size)]
                for i in range(size)
            ]
            determinant = Fraction(1)
            for pivot, expected in zip(ldl_pivots(matrix), principal_minors):
                determinant *= pivot
                self.assertEqual(determinant, expected)
