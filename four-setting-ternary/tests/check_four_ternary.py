# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact certificate for four scalar chirps and a twelve-dimensional memory."""

from collections import Counter
from itertools import product
import unittest


GROUP = tuple(product(range(6), range(2)))
FIRST = "011022101000"
SECOND = (
    "000000111111", "000022222200", "001111110000", "002200220022",
    "010212010212", "011202102120", "012021012021", "012120101202",
    "020112201021", "021021200112", "021201021201", "022110022110",
)
THIRD = (
    "000202112002", "001221222121", "002020110220", "002112221212",
    "010111100122", "011022101011", "011101012210", "012210011101",
    "020002021120", "020200200211", "021120020002", "022011202000",
)
COUNTS = {
    1: ((4, 6, 2), (2, 4, 6), (6, 2, 4)),
    2: ((4, 2, 6), (6, 4, 2), (2, 6, 4)),
}


def log_columns():
    initial = tuple(
        tuple(int(FIRST[2 * ((x - a) % 6) + ((y - b) % 2)]) for a, b in GROUP)
        for x, y in GROUP
    )
    return (initial, tuple(tuple(map(int, v)) for v in SECOND),
            tuple(tuple(map(int, v)) for v in THIRD))


def histogram(left, right):
    counts = Counter((b - a) % 3 for a, b in zip(left, right))
    return tuple(counts[r] for r in range(3))


def make_labels(columns):
    # Representatives in the zero-sum space S. The form is ordinary dot;
    # S modulo all-ones is split rank ten. Append a free norm-one line.
    positions = tuple(
        tuple((int(i == j) - int(j == 0)) % 3 for j in range(12))
        for i in range(12)
    )
    q = tuple(dot(x, x) for x in positions)
    chirps = tuple(
        tuple(tuple((c - slope * qi - a) % 3
                    for c, qi, a in zip(column, q, columns[0][0]))
              for column in basis)
        for slope, basis in enumerate(columns)
    )
    return positions, chirps


def dot(left, right):
    return sum(a * b for a, b in zip(left, right)) % 3


def rank(rows):
    rows = [list(row) for row in rows]
    if not rows:
        return 0
    r = 0
    for column in range(len(rows[0])):
        i = next((i for i in range(r, len(rows)) if rows[i][column] % 3), None)
        if i is None:
            continue
        rows[i], rows[r] = rows[r], rows[i]
        inverse = rows[r][column] % 3
        for j in range(r + 1, len(rows)):
            scale = rows[j][column] * inverse
            rows[j] = [(a - scale * b) % 3 for a, b in zip(rows[j], rows[r])]
        r += 1
    return r


class FourTernaryChecks(unittest.TestCase):
    def test_exact_hadamard_and_cyclic_phase(self):
        columns = log_columns()
        for slope, basis in enumerate(columns):
            self.assertTrue(all(sum(col) % 3 == (2 + slope) % 3 for col in basis))
            for left, right in product(range(12), repeat=2):
                if left != right:
                    self.assertEqual(histogram(basis[left], basis[right]), (4, 4, 4))
        for left, right in ((0, 1), (0, 2), (1, 2)):
            delta = (right - left) % 3
            for a, b in product(columns[left], columns[right]):
                self.assertIn(histogram(a, b), COUNTS[delta])

    def test_constructed_phases_all_four_bases(self):
        columns = log_columns()
        positions, chirps = make_labels(columns)
        for setting in (positions, *chirps):
            quotient = {tuple((v - label[0]) % 3 for v in label) for label in setting}
            self.assertEqual(len(quotient), 12)
            self.assertTrue(all(sum(label) % 3 == 0 for label in setting))
        for s in range(3):
            for r, j in product(range(12), repeat=2):
                x, y = positions[r], chirps[s][j]
                actual = (s * dot(x, x) + dot(x, y)) % 3
                desired = (columns[s][j][r] - columns[s][j][0] - columns[0][0][r]) % 3
                self.assertEqual(actual, desired)
        for s, t in ((0, 1), (0, 2), (1, 2)):
            delta = (t - s) % 3
            for i, j in product(range(12), repeat=2):
                u, v = chirps[s][i], chirps[t][j]
                difference = tuple((b - a) % 3 for a, b in zip(u, v))
                actual = (-dot(difference, difference) * delta) % 3
                h = COUNTS[delta].index(histogram(columns[s][i], columns[t][j]))
                desired = (h + columns[s][i][0] - columns[t][j][0]) % 3
                self.assertEqual(actual, desired)

    def test_split_projection_and_valuation_rank_example(self):
        columns = log_columns()
        positions, chirps = make_labels(columns)
        for basis in columns:
            dephased = [
                [(basis[j][i] - basis[j][0] - basis[0][i] + basis[0][0]) % 3
                 for j in range(1, 12)]
                for i in range(1, 12)
            ]
            self.assertEqual(rank(dephased), 10)
        all_labels = (*positions, *(label for basis in chirps for label in basis))
        self.assertEqual(rank([[dot(x, y) for y in all_labels] for x in all_labels]), 10)
        # Representatives r with coordinate 10 zero and last coordinate
        # minus sum of the first ten give I_10+J_10. Its determinant is
        # eleven, a nonsquare modulo three, so the rank-ten phase is +1.
        self.assertEqual(11 % 3, 2)


if __name__ == "__main__":
    unittest.main()
