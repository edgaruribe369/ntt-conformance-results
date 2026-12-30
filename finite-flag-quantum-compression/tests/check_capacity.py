"""Local checks for capacity just below the direct-sum output dimension."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from math import isclose, sqrt
from random import Random
from unittest import TestCase, main


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def transpose(matrix):
    return list(map(list, zip(*matrix)))


def multiply(left, right):
    columns = transpose(right)
    return [[dot(row, col) for col in columns] for row in left]


def helmert_col(size, index):
    scale = sqrt((index + 1) * (index + 2))
    return [1 / scale if i <= index else -(index + 1) / scale if i == index + 1 else 0.0
            for i in range(size)]


def extremal_isometry(sectors, width, deficit):
    output_dim = sectors * width
    columns = []
    for i in range(width):
        if i < deficit:
            for k in range(sectors - 1):
                column = [0.0] * output_dim
                for sector, value in enumerate(helmert_col(sectors, k)):
                    column[sector * width + i] = value
                columns.append(column)
        else:
            for sector in range(sectors):
                column = [0.0] * output_dim
                column[sector * width + i] = 1.0
                columns.append(column)
    return transpose(columns)


def random_isometry(height, width, random):
    columns = []
    for _ in range(width):
        col = [random.normalvariate(0, 1) for _ in range(height)]
        for unit in columns:
            overlap = dot(col, unit)
            col = [value - overlap * component for value, component in zip(col, unit)]
        length = sqrt(dot(col, col))
        columns.append([x / length for x in col])
    return transpose(columns)


class DirectSumChecks(TestCase):
    def test_explicit_helmert_complement_matches_sector_bound(self):
        for sectors in range(2, 6):
            for width in range(1, 6):
                for deficit in range(1, width + 1):
                    matrix = extremal_isometry(sectors, width, deficit)
                    columns = transpose(matrix)
                    m = sectors * width - deficit
                    self.assertEqual(len(columns), m)
                    for i, row in enumerate(multiply(columns, matrix)):
                        for j, entry in enumerate(row):
                            self.assertAlmostEqual(entry, float(i == j))
                    traces = []
                    for sector in range(sectors):
                        start = sector * width
                        block = matrix[start:start + width]
                        diagonal = multiply(block, transpose(block))
                        for i, row in enumerate(diagonal):
                            eigenvalue = 1 - 1 / sectors if i < deficit else 1
                            for j, value in enumerate(row):
                                self.assertAlmostEqual(value, eigenvalue if i == j else 0)
                        traces.append(sum(sqrt(diagonal[i][i]) for i in range(width)))
                    fidelity = sum(t * t for t in traces) / m**2
                    target = sectors * (width - deficit + deficit * sqrt(1 - 1 / sectors))**2 / m**2
                    self.assertAlmostEqual(fidelity, target)

    def test_qutrit_routed_through_two_qubit_sectors(self):
        half = sqrt(0.5)
        branches = (
            [[1.0, 0.0, 0.0], [0.0, half, 0.0]],
            [[0.0, half, 0.0], [0.0, 0.0, 1.0]],
        )
        decoders = (
            [[1.0, 0.0], [0.0, 1.0], [0.0, 0.0]],
            [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]],
        )
        products = [multiply(d, a) for d, a in zip(decoders, branches)]
        gram = [multiply(transpose(a), a) for a in branches]
        for i in range(3):
            for j in range(3):
                self.assertAlmostEqual(sum(g[i][j] for g in gram), float(i == j))
        fidelity = sum(sum(a[i][i] for i in range(3))**2 for a in products) / 9
        self.assertAlmostEqual(fidelity, (3 + 2 * sqrt(2)) / 9)
        self.assertLess(fidelity, Fraction(2, 3))

    def test_disjoint_complements_give_an_exact_near_width_parent(self):
        for sectors in range(2, 6):
            for complement in range(1, 4):
                for extra in range(4):
                    m = sectors * complement + extra
                    width = m - complement
                    occupied_complement = sectors * complement
                    # Weighted projection sum, diagonal in this coordinate model.
                    eigenvalues = [1 - 1 / sectors] * occupied_complement + [1] * extra
                    traces = []
                    seen = [0.0] * m
                    for sector in range(sectors):
                        omitted = range(sector * complement, (sector + 1) * complement)
                        amplitudes = [0.0 if j in omitted else 1 / sqrt(sectors * eigenvalues[j])
                                      for j in range(m)]
                        self.assertEqual(sum(x > 0 for x in amplitudes), width)
                        traces.append(sum(amplitudes))
                        for j, value in enumerate(amplitudes):
                            seen[j] += value**2
                    for value in seen:
                        self.assertAlmostEqual(value, 1)
                    fidelity = sum(t * t for t in traces) / m**2
                    target = (extra + occupied_complement * sqrt(1 - 1 / sectors))**2 / m**2
                    self.assertAlmostEqual(fidelity, target)
                    self.assertLessEqual(fidelity, width / m + 1e-14)

    def test_random_rank_projections_respect_sharp_bound_for_qubit_sectors(self):
        random = Random(20261230)
        for sectors in range(2, 7):
            for deficit in (1, 2):
                m = 2 * sectors - deficit
                target = sectors * (2 - deficit + deficit * sqrt(1 - 1 / sectors))**2 / m**2
                for _ in range(12):
                    matrix = random_isometry(2 * sectors, m, random)
                    objective = 0
                    for i in range(0, 2 * sectors, 2):
                        diag0, diag1 = dot(matrix[i], matrix[i]), dot(matrix[i + 1], matrix[i + 1])
                        offdiag = dot(matrix[i], matrix[i + 1])
                        det = diag0 * diag1 - offdiag**2
                        objective += diag0 + diag1 + 2 * sqrt(max(0.0, det))
                    fidelity = objective / m**2
                    self.assertTrue(fidelity <= target or isclose(fidelity, target, abs_tol=1e-12))


if __name__ == "__main__":
    main()
