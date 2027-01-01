#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact qutrit Wigner certification using integers in Z[omega]."""

from collections import Counter
from itertools import combinations, permutations

ZERO = (0, 0)
ONE = (1, 0)
ROOTS = [ONE, (0, 1), (-1, -1)]


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def multiply(left, right):
    a, b = left
    c, d = right
    return a * c - b * d, a * d + b * c - b * d


def scale(value, scalar):
    return value[0] * scalar, value[1] * scalar


def ring_sum(values):
    result = ZERO
    for value in values:
        result = add(result, value)
    return result


def ring_product(values):
    result = ONE
    for value in values:
        result = multiply(result, value)
    return result


def matrix_add(left, right):
    return [[add(left[i][j], right[i][j]) for j in range(3)] for i in range(3)]


def matrix_scale(matrix, scalar):
    return [[scale(value, scalar) for value in row] for row in matrix]


def matrix_multiply(left, right):
    return [[ring_sum(multiply(left[i][k], right[k][j]) for k in range(3))
             for j in range(3)] for i in range(3)]


def trace(matrix):
    value, imaginary = ring_sum(matrix[i][i] for i in range(3))
    assert imaginary == 0
    return value


def phase_point(position, momentum):
    return [[ROOTS[2 * momentum * (position - j) % 3] if (2 * position - j) % 3 == i
             else ZERO for j in range(3)] for i in range(3)]


def identity():
    return [[ONE if i == j else ZERO for j in range(3)] for i in range(3)]


def principal_minor(matrix, indices):
    signed_terms = []
    for perm in permutations(indices):
        inversions = sum(perm[i] > perm[j] for i in range(len(perm))
                         for j in range(i + 1, len(perm)))
        value = ring_product(matrix[i][j] for i, j in zip(indices, perm))
        signed_terms.append(scale(value, (-1) ** inversions))
    value, imaginary = ring_sum(signed_terms)
    assert imaginary == 0
    return value


def test_wigner_sums(points):
    """All negative Wigner witnesses are bounded, and classify equality."""
    singular = Counter()
    for size in range(10):
        for subset in combinations(range(9), size):
            shifted = identity()
            for index in subset:
                shifted = matrix_add(shifted, points[index])
            assert all(principal_minor(shifted, indices) >= 0
                       for order in (1, 2, 3) for indices in combinations(range(3), order))
            if principal_minor(shifted, (0, 1, 2)) == 0:
                singular[size] += 1
                assert any(principal_minor(shifted, indices) > 0
                           for indices in combinations(range(3), 2))
    assert singular == {1: 9, 2: 36}
    print("512 phase-point witnesses checked; exactly 45 rank-one equality states")


def determinant(matrix):
    """Fraction-free elimination with exact, sign-corrected pivoting."""
    rows = [list(row) for row in matrix]
    sign = divisor = 1
    for column in range(len(rows) - 1):
        pivot_row = next((i for i in range(column, len(rows)) if rows[i][column]), None)
        if pivot_row is None:
            return 0
        if pivot_row != column:
            rows[column], rows[pivot_row] = rows[pivot_row], rows[column]
            sign = -sign
        pivot = rows[column][column]
        for i in range(column + 1, len(rows)):
            for j in range(column + 1, len(rows)):
                numerator = rows[i][j] * pivot - rows[i][column] * rows[column][j]
                rows[i][j], remainder = divmod(numerator, divisor)
                assert remainder == 0
            rows[i][column] = 0
        divisor = pivot
    return sign * rows[-1][-1]


def test_minimum_outcomes(points):
    labels = [(i,) for i in range(9)] + list(combinations(range(9), 2))
    states = []
    for label in labels:
        if len(label) == 1:
            state = matrix_scale(matrix_add(identity(), matrix_scale(points[label[0]], -1)), 3)
        else:
            i, j = label
            twice_sum = matrix_add(matrix_scale(identity(), 2),
                                   matrix_scale(matrix_add(points[i], points[j]), -1))
            state = matrix_add(matrix_multiply(twice_sum, twice_sum),
                               matrix_scale(twice_sum, -1))
        assert trace(state) == 6
        assert matrix_multiply(state, state) == matrix_scale(state, 6)
        states.append(state)

    gram = []
    for first in states:
        row = []
        for second in states:
            integer_trace = trace(matrix_multiply(first, second))
            entry, remainder = divmod(integer_trace, 3)
            assert remainder == 0
            row.append(entry)
        gram.append(row)
    assert {value for row in gram for value in row} == {0, 1, 3, 4, 7, 9, 12}

    tested = 0
    for count in range(1, 5):
        for indices in combinations(range(len(states)), count):
            tested += 1
            matrix = [[gram[i][j] for j in indices] for i in indices]
            if determinant(matrix) == 0:
                continue  # A minimal positive decomposition is independent.
            bordered = [row + [12] for row in matrix] + [[1] * count + [3]]
            assert determinant(bordered) != 0  # Equations Gw=1 and sum(w)=3 are inconsistent.

    selected = [(0,), (1, 2), (3, 4), (5, 7), (6, 8)]
    coefficients = [3, 2, 2, 3, 2]  # Four times the POVM weights.
    witness = matrix_scale(identity(), 0)
    for label, coefficient in zip(selected, coefficients):
        witness = matrix_add(witness, matrix_scale(states[labels.index(label)], coefficient))
    assert witness == matrix_scale(identity(), 24)
    centered = [(0,), (1, 2), (3, 6), (4, 8), (5, 7)]
    witness = matrix_scale(states[0], 2)  # Twice the centered POVM weights.
    for label in centered[1:]:
        witness = matrix_add(witness, states[labels.index(label)])
    assert witness == matrix_scale(identity(), 12)
    print(f"{tested} smaller subsets excluded; two exact five-effect identities verified")


if __name__ == "__main__":
    phase_points = [phase_point(q, z) for q in range(3) for z in range(3)]
    test_wigner_sums(phase_points)
    test_minimum_outcomes(phase_points)
