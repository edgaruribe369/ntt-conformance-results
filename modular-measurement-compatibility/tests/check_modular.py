"""Independent checks of the modular parent and an eight-level exact threshold."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from cmath import exp
from fractions import Fraction as F
from itertools import product
from math import gcd, pi, sqrt
from unittest import TestCase, main


def adjoint(matrix):
    return tuple(tuple(value.conjugate() for value in row) for row in zip(*matrix))


def matmul(left, right):
    columns = tuple(zip(*right))
    return tuple(tuple(sum(a * b for a, b in zip(row, column))
                       for column in columns) for row in left)


def effect_sum(*effects):
    return tuple(tuple(sum(values) for values in zip(*rows)) for rows in zip(*effects))


def scale(scalar, matrix):
    return tuple(tuple(scalar * value for value in row) for row in matrix)


def outer(vector):
    return tuple(tuple(a * b.conjugate() for b in vector) for a in vector)


def measure_modulo(dimension, outcomes, fourier=False):
    measurements = []
    for residue in range(outcomes):
        states = []
        for label in range(residue, dimension, outcomes):
            if fourier:
                states.append(tuple(exp(2j * pi * j * label / dimension) / sqrt(dimension)
                                    for j in range(dimension)))
            else:
                states.append(tuple(int(j == label) for j in range(dimension)))
        measurements.append(effect_sum(*(outer(state) for state in states)))
    return measurements


def field_add(x, y):
    return x[0] + y[0], x[1] + y[1]


def field_mul(x, y):
    return (x[0] * y[0] + 2 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


class ModularReadoutChecks(TestCase):
    def assertMatrixClose(self, left, right):
        self.assertEqual(len(left), len(right))
        for lrow, rrow in zip(left, right):
            for actual, expected in zip(lrow, rrow):
                self.assertAlmostEqual(abs(actual - expected), 0)

    def test_weyl_commutator_orders(self):
        for dimension in range(2, 30):
            divisors = [number for number in range(1, dimension + 1)
                        if dimension % number == 0]
            for a, b in product(divisors, repeat=2):
                exponent = F(dimension, a * b)
                self.assertEqual(exponent.denominator, a * b // gcd(a * b, dimension))
                self.assertEqual(a % exponent.denominator, 0)
                self.assertEqual(b % exponent.denominator, 0)

    def test_exact_threshold_and_strict_exclusion(self):
        # The field coordinates (constant, coefficient of sqrt(2)).
        eta = (F(3, 7), F(1, 7))
        self.assertEqual(field_mul(eta, (3, -1)), (1, 0))
        loss_coefficient = (F(1), -F(1, 2))
        doubled_loss = (F(2, 7), -F(1, 14))
        self.assertEqual(field_mul(eta, loss_coefficient), doubled_loss)
        # At eta=2/3 and n=2 the necessary diagonal cap implies x >= 7/8.
        # The largest possible equal overlap is (1 + 1/sqrt(2))/2,
        # which is strictly smaller since (3/4)^2 is greater than 1/2.
        x = 1 - ((1 - F(2, 3)) / 4) / F(2, 3)
        self.assertEqual(x, F(7, 8))
        self.assertGreater((2 * x - 1) ** 2, F(1, 2))
        self.assertLess(F(2, 3) ** 2, F(1, 2))

    def test_full_eight_dimensional_parent_at_threshold(self):
        eta = 1 / (3 - sqrt(2))
        p = (1 - eta) / 4
        computational = measure_modulo(8, 4)
        fourier = measure_modulo(8, 4, fourier=True)
        identity = tuple(tuple(int(i == j) for j in range(8)) for i in range(8))
        zero = scale(0, identity)
        parent = {(x, y): zero for x, y in product(range(4), repeat=2)}

        # Projectors onto common sectors of the two squared coarse generators.
        for residue, sign in product(range(2), (1, -1)):
            sector_columns = tuple(
                tuple((int(j == residue + 2 * bit) + sign * int(j == residue + 2 * bit + 4))
                      / sqrt(2) for j in range(8))
                for bit in range(2)
            )
            sector = matmul(adjoint(sector_columns), sector_columns)
            active_a = (residue, residue + 2)
            offset_b = int(sign < 0)
            active_b = (offset_b, offset_b + 2)
            for x, y in product(range(4), repeat=2):
                x_active, y_active = x in active_a, y in active_b
                if x_active and y_active:
                    projector_a = matmul(sector, computational[x])
                    projector_b = matmul(sector, fourier[y])
                    overlap = matmul(projector_a, projector_b)
                    bisector = scale(1 / (2 + sqrt(2)), effect_sum(
                        projector_a, projector_b, scale(sqrt(2), overlap),
                        scale(sqrt(2), adjoint(overlap))
                    ))
                    # Every bisector is an orthogonal rank-one projector.
                    self.assertMatrixClose(matmul(bisector, bisector), bisector)
                    self.assertMatrixClose(adjoint(bisector), bisector)
                    self.assertAlmostEqual(sum(bisector[i][i] for i in range(8)).real, 1)
                    block = scale(eta / 2, bisector)
                elif x_active:
                    block = scale(p, matmul(sector, computational[x]))
                elif y_active:
                    block = scale(p, matmul(sector, fourier[y]))
                else:
                    block = zero
                parent[x, y] = effect_sum(parent[x, y], block)

        for outcome in range(4):
            expected_a = effect_sum(scale(eta, computational[outcome]), scale(p, identity))
            expected_b = effect_sum(scale(eta, fourier[outcome]), scale(p, identity))
            self.assertMatrixClose(effect_sum(*(parent[outcome, y] for y in range(4))),
                                   expected_a)
            self.assertMatrixClose(effect_sum(*(parent[x, outcome] for x in range(4))),
                                   expected_b)


if __name__ == "__main__":
    main()
