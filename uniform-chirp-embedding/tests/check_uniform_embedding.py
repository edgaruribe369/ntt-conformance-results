# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact checks for quadratic phase compression of a Latin Hadamard triple."""

from collections import Counter
from itertools import combinations, product
from random import Random
import unittest


BITS = (0, 1)
SETTINGS = (0, 1, 2)
TYPES = tuple(product(SETTINGS, BITS, BITS))
MONOMIALS = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))
TYPE_INDEX = {key: index for index, key in enumerate(TYPES)}


def hadamard_phase(row_bit, row, column_bit, column, nonsquare):
    """The quadratic log-Hadamard formula evaluated over the integers."""
    if row_bit == 0:
        if column_bit == 0:
            return 2 * row * column
        return 2 * nonsquare * row * column + (1 - nonsquare) * row**2
    if column_bit == 0:
        return column**2 - 2 * nonsquare * row * column
    return (
        nonsquare * column**2
        - 2 * nonsquare * row * column
        + (nonsquare - nonsquare**2) * row**2
    )


def transition(left, right, nonsquare):
    """Phase exponents on the row, column and symbol partition bases."""
    g, a, h, u, v = left
    j, b, i, w, x = right
    if g == j:
        return 0
    if g > j:
        return -transition(right, left, nonsquare)

    if g == 0:
        positive = hadamard_phase(a, u, i, x, nonsquare)
        if j == 1:
            negative = hadamard_phase(b, w, h, v, nonsquare)
        else:
            negative = hadamard_phase(a ^ b, w - u, h, v, nonsquare)
    else:
        positive = hadamard_phase(a ^ b, w - u, i, x, nonsquare)
        negative = hadamard_phase(a ^ b, w - u, h, v, nonsquare)
    return positive - negative


def gram_entry(left, right, nonsquare, slope):
    if left[0] > right[0]:
        return gram_entry(right, left, nonsquare, slope)
    multiplier = 2 * slope if (left[0], right[0]) == (1, 2) else 1
    return multiplier * transition(left, right, nonsquare)


def coefficient_matrix(p, nonsquare, slope):
    """Read a homogeneous quadratic polynomial from unit-vector values."""
    size = len(TYPES) * len(MONOMIALS)
    result = [[0] * size for _ in range(size)]
    unit_vectors = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
    for i, left in enumerate(TYPES):
        for j, right in enumerate(TYPES):
            if left[0] >= right[0]:
                continue

            def value(point):
                return gram_entry(left + point[:2], right + point[2:], nonsquare, slope)

            squares = [value(unit) for unit in unit_vectors]
            for a, b in combinations(range(4), 2):
                point = tuple(x + y for x, y in zip(unit_vectors[a], unit_vectors[b]))
                coefficient = value(point) - squares[a] - squares[b]
                exponents = tuple(int(m in (a, b)) for m in range(4))
                row = 6 * i + MONOMIALS.index(exponents[:2])
                column = 6 * j + MONOMIALS.index(exponents[2:])
                result[row][column] = result[column][row] = coefficient % p
            for a, coefficient in enumerate(squares):
                exponents = tuple(2 * int(a == m) for m in range(4))
                row = 6 * i + MONOMIALS.index(exponents[:2])
                column = 6 * j + MONOMIALS.index(exponents[2:])
                result[row][column] = result[column][row] = coefficient % p
    return result


def modular_rank(matrix, p):
    rows = [list(line) for line in matrix]
    rank = 0
    for column in range(len(rows[0])):
        pivot_index = next((i for i in range(rank, len(rows)) if rows[i][column]), None)
        if pivot_index is None:
            continue
        rows[rank], rows[pivot_index] = rows[pivot_index], rows[rank]
        pivot = rows[rank]
        inverse = pow(pivot[column], -1, p)
        for row in rows[rank + 1:]:
            if row[column]:
                scale = row[column] * inverse
                row[column:] = [(a - scale * b) % p for a, b in zip(row[column:], pivot[column:])]
        rank += 1
        if rank == len(rows):
            break
    return rank


def congruence_pivots(matrix, p):
    """Return nonzero diagonal coefficients, retaining their square classes."""
    a = [list(row) for row in matrix]
    diagonal = []
    while a:
        i = next((i for i, row in enumerate(a) if row[i]), None)
        if i is None:
            pair = next(((i, j) for i, row in enumerate(a) for j, v in enumerate(row) if v), None)
            if pair is None:
                break
            i, j = pair
            a[i] = [(u + v) % p for u, v in zip(a[i], a[j])]
            for row in a:
                row[i] = (row[i] + row[j]) % p
        pivot = a[i][i]
        diagonal.append(pivot)
        inverse = pow(pivot, -1, p)
        indices = [j for j in range(len(a)) if j != i]
        a = [
            [(a[j][k] - a[j][i] * inverse * a[i][k]) % p for k in indices]
            for j in indices
        ]
    return diagonal


def is_split(diagonal, p):
    if len(diagonal) % 2:
        return False
    determinant = (-1)**(len(diagonal) // 2)
    for entry in diagonal:
        determinant = determinant * entry % p
    return pow(determinant, (p - 1)//2, p) == 1


def submatrix(matrix, rows, columns):
    return [[matrix[i][j] for j in columns] for i in rows]


class UniformEmbeddingChecks(unittest.TestCase):
    def test_hadamard_input(self):
        for p in (3, 5, 7, 11):
            labels = tuple(product(BITS, range(p)))
            for nonsquare in range(2, p):
                if pow(nonsquare, (p-1)//2, p) != p-1:
                    continue
                rows = [
                    [hadamard_phase(a, u, h, v, nonsquare) for h, v in labels]
                    for a, u in labels
                ]
                for first, second in combinations(rows, 2):
                    self.assertEqual(Counter((i-j) % p for i, j in zip(first, second)),
                                     {i: 2 for i in range(p)})

    def test_component_ranks_and_split_type(self):
        zero_degree = [6 * i for i in range(len(TYPES))]
        first_degree = [6 * i + j for i in range(len(TYPES)) for j in (1, 2)]
        second_degree = [6 * i + j for i in range(len(TYPES)) for j in (3, 4, 5)]
        for p in (3, 5, 7, 11, 13):
            for nonsquare in range(2, p):
                if pow(nonsquare, (p-1)//2, p) != p-1:
                    continue
                for slope in (1, p - 1):
                    coefficient = coefficient_matrix(p, nonsquare, slope)
                    constant_quadratic = submatrix(coefficient, zero_degree, second_degree)
                    linear_linear = submatrix(coefficient, first_degree, first_degree)
                    expected = 8 if nonsquare == p-1 else 9
                    self.assertEqual(modular_rank(constant_quadratic, p), expected)
                    pivots = congruence_pivots(linear_linear, p)
                    self.assertEqual(len(pivots), 12)
                    self.assertTrue(is_split(pivots, p))
                    pivots = congruence_pivots(coefficient, p)
                    self.assertEqual(len(pivots), 12 + 2 * expected)
                    self.assertTrue(is_split(pivots, p))

    def test_evaluation_matches_full_gram(self):
        for p, nonsquare, slope in ((3, 2, 2), (5, 2, 1)):
            coefficient = coefficient_matrix(p, nonsquare, slope)
            coordinates = [(u, v) for u, v in product(range(p), repeat=2)]
            supported = [tuple((u**i * v**j) % p for i, j in MONOMIALS)
                         for u, v in coordinates]
            labels = [
                (types + coords, 6 * type_index, values)
                for type_index, types in enumerate(TYPES)
                for coords, values in zip(coordinates, supported)
            ]
            for (left, i, weights), (right, j, other) in combinations(labels, 2):
                expected = gram_entry(left, right, nonsquare, slope) % p
                value = sum(
                    weights[a] * coefficient[i + a][j + b] * other[b]
                    for a, b in product(range(6), repeat=2)
                )
                self.assertEqual(value % p, expected)

    def test_gauge_directions_and_column_spans(self):
        constant = [6 * i for i in range(len(TYPES))]
        quadratic = [6 * i + j for i in range(len(TYPES)) for j in (3, 4, 5)]
        for p, nonsquare, slope in ((3, 2, 2), (5, 2, 3), (7, 6, 4), (11, 7, 2)):
            matrix = coefficient_matrix(p, nonsquare, slope)
            rectangle = submatrix(matrix, constant, quadratic)
            e1 = [int(setting == 1) for setting, _, _ in TYPES]
            e2 = [int(setting == 2) for setting, _, _ in TYPES]
            position_gauge = [(-a - b) % p for a, b in zip(e1, e2)]
            fourier_gauge = [
                (int(setting == 0) - 2 * slope * int(setting == 2)) % p
                for setting, _, _ in TYPES
            ]

            def extend(block, vector):
                return [row + [value] for row, value in zip(block, vector)]

            rank = modular_rank(rectangle, p)
            self.assertEqual(modular_rank(extend(rectangle, position_gauge), p), rank)
            self.assertEqual(modular_rank(extend(rectangle, fourier_gauge), p), rank + 1)
            for setting, vector in ((0, e2), (1, e2), (2, e1)):
                columns = [row[12 * setting:12 * (setting + 1)] for row in rectangle]
                self.assertEqual(modular_rank(extend(columns, vector), p),
                                 modular_rank(columns, p))

    def test_arbitrary_label_rephasings_preserve_rank_lower_bound(self):
        rng = Random(100)
        for p, nonsquare, slope in ((3, 2, 2), (5, 2, 3)):
            labels = tuple(product(SETTINGS, BITS, BITS, range(p), range(p)))
            size = len(labels)
            original = [[gram_entry(left, right, nonsquare, slope) % p
                         for right in labels] for left in labels]
            expected = 28 if nonsquare == p - 1 else 30
            self.assertEqual(modular_rank(original, p), expected)

            mixed_degree = [
                ((g + h + a) * u + (a + g) * v**2 + (g + h) * u * v**2) % p
                for g, a, h, u, v in labels
            ]
            arbitrary = [rng.randrange(p) for _ in range(size)]
            for phases in (mixed_degree, arbitrary):
                rephased = [row[:] for row in original]
                for i, j in combinations(range(size), 2):
                    left, right = labels[i][0], labels[j][0]
                    if left == right:
                        continue
                    multiplier = 2 * slope if (left, right) == (1, 2) else 1
                    value = (original[i][j] + multiplier * (phases[j] - phases[i])) % p
                    rephased[i][j] = rephased[j][i] = value
                self.assertGreaterEqual(modular_rank(rephased, p), expected)

    def test_transition_cocycle_exactly(self):
        for p, nonsquare in ((3, 2), (5, 2)):
            labels = tuple(product(BITS, BITS, range(p), range(p)))
            minors = {
                (i, j): [[transition((i,) + a, (j,) + b, nonsquare) % p for b in labels]
                          for a in labels]
                for i, j in combinations(SETTINGS, 2)
            }
            root_size = 2 * p
            for matrix in minors.values():
                for first, second in combinations(matrix, 2):
                    counts = Counter((a-b) % p for a, b in zip(first, second))
                    self.assertEqual(len(set(counts.values())), 1)
                    self.assertEqual(len(counts), p)
            for i, first in enumerate(minors[0, 1]):
                for j, second in enumerate(zip(*minors[1, 2])):
                    offset = minors[0, 2][i][j]
                    counts = Counter((a+b-offset) % p for a, b in zip(first, second))
                    counts[0] -= root_size
                    self.assertEqual(len({counts[a] for a in range(p)}), 1)


if __name__ == "__main__":
    unittest.main(verbosity=2)
