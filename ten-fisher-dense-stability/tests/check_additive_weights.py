# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Exact tangent constraints for cross weights at the ten-score Fisher crossing."""

from itertools import combinations, combinations_with_replacement
from unittest import TestCase


def tensor(left, right):
    return tuple(x * y for x in left for y in right)


def combine(left, right, sign):
    return tuple(x + sign * y for x, y in zip(left, right))


def pairs_of_axes():
    basis = tuple(tuple(int(i == j) for i in range(3)) for j in range(3))
    axis_pairs = [(basis[i], basis[j]) for i in range(3) for j in range(3) if i != j]
    axis_pairs.extend(
        (combine(basis[i], basis[j], 1), combine(basis[i], basis[j], -1))
        for i, j in combinations(range(3), 2)
    )
    return axis_pairs


def coefficients():
    unknowns = tuple(combinations_with_replacement(range(9), 2))
    matrix = []
    for a, a_perp in pairs_of_axes():
        for b, b_perp in pairs_of_axes():
            p = tensor(a, b)
            v = tensor(a_perp, b_perp)
            matrix.append([
                p[i] * v[j] + (p[j] * v[i] if i != j else 0) for i, j in unknowns
            ])
    return unknowns, matrix


def rank_modulo(rows, modulus=101):
    matrix = [[x % modulus for x in row] for row in rows]
    pivot = 0
    for column in range(len(matrix[0])):
        candidate = next((row for row in range(pivot, len(matrix)) if matrix[row][column]), None)
        if candidate is None:
            continue
        matrix[pivot], matrix[candidate] = matrix[candidate], matrix[pivot]
        pivot_row = matrix[pivot]
        inverse = pow(pivot_row[column], -1, modulus)
        for row in matrix[pivot + 1:]:
            coefficient = row[column] * inverse % modulus
            row[column:] = [
                (x - coefficient * y) % modulus for x, y in zip(row[column:], pivot_row[column:])
            ]
        pivot += 1
    return pivot


class AdditiveWeightTests(TestCase):
    def test_tangent_constraints_have_rank_34(self):
        _, matrix = coefficients()
        self.assertEqual(rank_modulo(matrix), 34)

    def test_every_additive_direction_satisfies_the_constraints(self):
        positions, matrix = coefficients()
        for factor in (0, 1):
            for i, j in combinations_with_replacement(range(3), 2):
                values = []
                for s, t in positions:
                    left, right = divmod(s, 3), divmod(t, 3)
                    values.append(int(
                        left[1 - factor] == right[1 - factor]
                        and tuple(sorted((left[factor], right[factor]))) == (i, j)
                    ))
                self.assertTrue(all(sum(a * b for a, b in zip(row, values)) == 0 for row in matrix))
