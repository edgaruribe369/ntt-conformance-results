"""Exact checks of compressed sign readouts and the unequal-activity certificate."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
from unittest import TestCase


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


class ReadoutChecks(TestCase):
    def test_binary_sign_parents_preserve_rational_marginals(self):
        for k in range(1, 18):
            dimension = 1 << k.bit_length()
            rows = [[(-1) ** ((z & a).bit_count() % 2) for a in range(1, k + 1)]
                    for z in range(dimension)]
            self.assertEqual([sum(col) for col in zip(*rows)], [0] * k)
            for i, j in combinations(range(k), 2):
                self.assertEqual(sum(row[i] * row[j] for row in rows), 0)

    def test_paley_12_gives_a_minimum_size_sign_array(self):
        prime = 11
        residues = {x * x % prime for x in range(1, prime)}

        def character(x):
            x %= prime
            return 0 if x == 0 else 1 if x in residues else -1

        rows = [[1] * 12] + [[1] + [character(y - x) - (x == y)
                                   for y in range(prime)] for x in range(prime)]
        self.assertTrue(all(x in (-1, 1) for row in rows for x in row))
        self.assertTrue(all(dot(left, right) == (12 if i == j else 0)
                            for (i, left), (j, right) in product(enumerate(rows), repeat=2)))
        columns = list(zip(*rows))
        for m in range(8, 12):
            lower = 4 * ((m + 4) // 4)
            self.assertEqual(lower, 12)
            self.assertTrue(all(dot(columns[i], columns[j]) == 0
                                for i, j in combinations(range(m + 1), 2)))

    def test_unequal_rate_parent_matches_rational_dual_certificate(self):
        weights = (44, 117, 240)
        coefficients = (4, 57, 176)
        law = {(0, 1): F(3, 5), (0, 2): F(1, 5), (2,): F(1, 5)}
        activities = tuple(sum(u for mask, u in law.items() if i in mask) for i in range(3))
        self.assertEqual(activities, (F(4, 5), F(3, 5), F(2, 5)))
        optimum = 0
        for k in range(4):
            for mask in combinations(range(3), k):
                load = sum(weights[i] ** 2 for i in mask)
                cap = 64 + sum(coefficients[i] for i in mask)
                self.assertGreaterEqual(cap ** 2, load)
                self.assertEqual(cap ** 2 == load, mask in law)
                if mask in law:
                    optimum += law[mask] * isqrt(load)
        self.assertEqual(optimum, 64 + dot(coefficients, activities))
        self.assertEqual(optimum, F(859, 5))
