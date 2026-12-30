# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact ternary non-power and quinary vector-space chirp examples."""

from collections import Counter
from itertools import product
from math import isqrt
import unittest


# Mathematical example from Tao (2004), cited in the paper.
TAO = (
    (0, 0, 0, 0, 0, 0),
    (0, 0, 1, 1, 2, 2),
    (0, 1, 0, 2, 2, 1),
    (0, 1, 2, 0, 1, 2),
    (0, 2, 2, 1, 0, 1),
    (0, 2, 1, 2, 1, 0),
)


def phase_minors(exponents, p):
    """Exponent tables for three Latin-partition product bases."""
    q = len(exponents)
    labels = tuple(product(range(q), repeat=2))
    row_column = [
        [(-exponents[b][u] + exponents[a][v]) % p for b, v in labels]
        for a, u in labels
    ]
    row_symbol = [
        [(-exponents[(c-a) % q][u] + exponents[a][w]) % p for c, w in labels]
        for a, u in labels
    ]
    column_symbol = [
        [(-exponents[(c-b) % q][v] + exponents[(c-b) % q][w]) % p for c, w in labels]
        for b, v in labels
    ]
    return row_column, column_symbol, row_symbol


def symmetric_gram(first, second, third, p):
    """Gram on the label symbols, for a chirp of slope one."""
    size = len(first)
    out = [[0] * (3 * size) for _ in range(3 * size)]
    for left, right, multiplier, matrix in (
        (0, 1, 1, first), (1, 2, 2, second), (0, 2, 1, third),
    ):
        for i, j in product(range(size), repeat=2):
            projection = multiplier * matrix[i][j] % p
            row = left * size + i
            col = right * size + j
            out[row][col] = out[col][row] = projection
    return out


def rank_factor(matrix, p):
    """Write a matrix as a sum of independent column-row products."""
    residual = [list(row) for row in matrix]
    columns, rows = [], []
    while True:
        edge = next(((i, j) for i, row in enumerate(residual)
                     for j, value in enumerate(row) if value), None)
        if edge is None:
            return columns, rows
        i, j = edge
        column = [row[j] for row in residual]
        inverse = pow(residual[i][j], -1, p)
        row = [value * inverse % p for value in residual[i]]
        for a, line in zip(column, residual):
            for b, value in enumerate(row):
                line[b] = (line[b] - a * value) % p
        columns.append(column)
        rows.append(row)


def symmetric_factor(matrix, p):
    """Realize the Gram as L diag(pivots) L^T by rank-one elimination."""
    residual = [row[:] for row in matrix]
    size = len(residual)
    columns, pivots = [], []
    while True:
        i = next((i for i in range(size) if residual[i][i]), None)
        if i is None:
            edge = next(((i, j) for i in range(size) for j in range(i+1, size)
                         if residual[i][j]), None)
            if edge is None:
                return columns, pivots
            i, j = edge
            # Pivot on the vector e_i + e_j when both self-pairings vanish.
            column = [(row[i] + row[j]) % p for row in residual]
            pivot = (column[i] + column[j]) % p
        else:
            column = [row[i] for row in residual]
            pivot = column[i]
        inverse = pow(pivot, -1, p)
        coordinate = [value * inverse % p for value in column]
        for a, row in zip(column, residual):
            for b, value in enumerate(coordinate):
                row[b] = (row[b] - a * value) % p
        columns.append(coordinate)
        pivots.append(pivot)


def gauss_unit_phase(pivots, p):
    """Logarithm in quarters of a turn from standard prime Gauss sums."""
    phase = len(pivots) if p % 4 == 3 else 0
    phase += 2 * sum(pow(pivot, (p-1)//2, p) == p-1 for pivot in pivots)
    return phase % 4


def assert_unitary(test, matrix, p):
    for i, j in product(range(len(matrix)), repeat=2):
        if i != j:
            counts = Counter((x-y) % p for x, y in zip(matrix[i], matrix[j]))
            test.assertEqual(len({counts[r] for r in range(p)}), 1)


def assert_composes(test, first, second, third, p):
    size = len(first)
    root_size = isqrt(size)
    test.assertEqual(root_size**2, size)
    for i, j in product(range(size), repeat=2):
        counts = Counter((first[i][u] + second[u][j] - third[i][j]) % p
                         for u in range(size))
        counts[0] -= root_size
        test.assertEqual(len({counts[r] for r in range(p)}), 1)


def dot(left, right, p):
    return sum(x*y for x, y in zip(left, right)) % p


class FieldChirpChecks(unittest.TestCase):
    def test_butson_latin_construction_and_symmetric_rank(self):
        p = 3
        assert_unitary(self, TAO, p)
        first, second, third = phase_minors(TAO, p)
        for minor in (first, second, third):
            assert_unitary(self, minor, p)
        assert_composes(self, first, second, third, p)
        gram = symmetric_gram(first, second, third, p)
        columns, pivots = symmetric_factor(gram, p)
        self.assertEqual(len(pivots), 28)
        self.assertEqual(Counter(pivots), {1: 14, 2: 14})
        self.assertEqual(gauss_unit_phase(pivots, p), 0)
        labels = tuple(zip(*columns))
        for i, j in product(range(len(labels)), repeat=2):
            inner = sum(coef * a * b for coef, a, b in zip(pivots, labels[i], labels[j]))
            self.assertEqual(inner % p, gram[i][j])
        for offset in (0, 36, 72):
            self.assertEqual(len(set(labels[offset:offset+36])), 36)

    def test_pair_rank_hyperbolic_embedding(self):
        p = 3
        first, second, third = phase_minors(TAO, p)
        pair_specs = ((0, 1, first, 1), (1, 2, second, 2), (0, 2, third, 1))
        labels = [[[] for _ in range(36)] for _ in range(3)]
        ranks = []
        for a, b, matrix, scalar in pair_specs:
            columns, rows = rank_factor(matrix, p)
            rank = len(columns)
            ranks.append(rank)
            zeros = [0] * rank
            for setting, block in enumerate(labels):
                for index, label in enumerate(block):
                    left = [col[index] for col in columns] if setting == a else zeros
                    right = [scalar * row[index] % p for row in rows] if setting == b else zeros
                    label.extend(left + right)
        self.assertEqual(ranks, [8, 10, 9])
        length = 2 * sum(ranks)
        for a, b, matrix, scalar in pair_specs:
            for i, j in product(range(36), repeat=2):
                x, y = labels[a][i], labels[b][j]
                self.assertEqual(len(x), length)
                self.assertEqual(len(y), length)
                offset = 0
                inner = 0
                for rank in ranks:
                    left = slice(offset, offset + rank)
                    right = slice(offset + rank, offset + 2 * rank)
                    inner += dot(x[left], y[right], p) + dot(x[right], y[left], p)
                    offset += 2 * rank
                self.assertEqual(inner % p, scalar * matrix[i][j] % p)

    def test_quinary_vector_space_contrasts(self):
        p = 5
        for rank in (1, 2):
            active = tuple(coords + (0,) for coords in product(range(p), repeat=rank))
            inverse = pow(4, -1, p)
            first = [[dot(x, y, p) for y in active] for x in active]
            second = [[(-inverse * sum((b-a)**2 for a, b in zip(y, z))) % p
                       for z in active] for y in active]
            third = [[(dot(x, x, p) + dot(x, z, p)) % p for z in active] for x in active]
            for minor in (first, second, third):
                assert_unitary(self, minor, p)
            # The midpoint coefficient is sqrt(5) on the coordinate line.
            if rank == 1:
                gauss_coefficients = Counter(x*x % p for x in range(p))
                for i, j in product(range(len(active)), repeat=2):
                    counts = Counter((first[i][u] + second[u][j] - third[i][j]) % p
                                     for u in range(len(active)))
                    self.assertEqual(counts, gauss_coefficients)
            else:
                assert_composes(self, first, second, third, p)
            self.assertEqual(gauss_unit_phase([1] * (rank + 1), p), 0)

    def test_affine_isotropic_graphs_and_offset(self):
        p = 3
        x_labels = [(u, u, u) for u in range(p)]
        z_labels = [(u, 2 * u % p, 2 * u % p) for u in range(p)]

        def bilinear(x, y):
            return (x[0] * y[0] + x[1] * y[1] - x[2] * y[2]) % p

        def triangle_counts(x, y_labels, z):
            counts = Counter()
            for y in y_labels:
                difference = tuple(a - b - 2 * c for a, b, c in zip(y, z, x))
                counts[-bilinear(difference, difference) % p] += 1
            return tuple(counts[j] for j in range(p))

        isotropic = [(u, 1, 1) for u in range(p)]
        nonisotropic = [(u, 1, 0) for u in range(p)]
        expected = (1, 0, 2)
        for x, z in product(x_labels, z_labels):
            self.assertEqual(triangle_counts(x, isotropic, z), expected)
        self.assertNotEqual(triangle_counts(x_labels[0], nonisotropic, z_labels[0]), expected)

    def test_dimension_27_gauss_obstruction(self):
        # Q(zeta_3) = Q(sqrt(-3)), so neither imaginary quarter phase
        # times an integer can be in the fraction field.
        for pivots in product((1, 2), repeat=3):
            self.assertIn(gauss_unit_phase(pivots, 3), (1, 3))


if __name__ == "__main__":
    unittest.main(verbosity=2)
