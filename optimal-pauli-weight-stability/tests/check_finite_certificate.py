# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe

"""Verify the minimal finite optimality certificate with exact modular ranks."""

from itertools import combinations_with_replacement
from unittest import TestCase


# Unit circle parametrization at the listed integer half-angle tangents.
MARKS = (
    (-3, -4), (-3, -3), (0, -3), (0, -1), (0, 0), (0, 5), (1, 0),
    (1, 4), (4, -5), (4, -2), (4, 5), (5, -5), (5, 3),
)
MODULUS = 101


def circle(t):
    factor = pow(1 + t * t, -1, MODULUS)
    return [(1 - t * t) * factor % MODULUS, 2 * t * factor % MODULUS]


def constraints(marks):
    diagonal, cross = [], []
    for t, s in marks:
        u, v = circle(t), circle(s)
        p = u + v
        q = [x * y % MODULUS for x in v for y in u]
        upper = tuple(combinations_with_replacement(range(4), 2))
        diagonal.append([
            (1 if i == j else 2) * p[i] * p[j] for i, j in upper
        ] + [
            -(2 if i == j else 4) * q[i] * q[j] for i, j in upper
        ])
        cross.append([x * y for x in p for y in q])
    return diagonal, cross


def rank(rows):
    matrix = [[value % MODULUS for value in row] for row in rows]
    pivot = 0
    for col in range(len(matrix[0])):
        selected = next((i for i in range(pivot, len(matrix)) if matrix[i][col]), None)
        if selected is None:
            continue
        matrix[pivot], matrix[selected] = matrix[selected], matrix[pivot]
        inverse = pow(matrix[pivot][col], -1, MODULUS)
        matrix[pivot] = [value * inverse % MODULUS for value in matrix[pivot]]
        for i in range(pivot + 1, len(matrix)):
            scale = matrix[i][col]
            matrix[i] = [(x - scale * y) % MODULUS for x, y in zip(matrix[i], matrix[pivot])]
        pivot += 1
    return pivot


class FiniteCertificateTests(TestCase):
    def test_thirteen_marks_reach_both_real_rank_bounds(self):
        diagonal, cross = constraints(MARKS)
        self.assertEqual((rank(diagonal), rank(cross)), (13, 12))
