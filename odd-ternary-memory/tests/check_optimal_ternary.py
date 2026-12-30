# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact phase and coordinate checks for the optimal odd-ternary embedding."""

from collections import Counter
from itertools import product
import unittest


GROUP = tuple(product(range(6), range(2)))
PHASE_WORDS = ("011022101000", "020211022000", "001001220101")
SIZE = len(GROUP)


def shift(x, y):
    """Group subtraction, with x as the minuend."""
    return ((x[0] - y[0]) % 6, (x[1] - y[1]) % 2)


def phase_matrix(word):
    phase = {x: int(entry) for x, entry in zip(GROUP, word)}
    return [[phase[shift(y, x)] for y in GROUP] for x in GROUP]


def transpose(matrix):
    return [list(row) for row in zip(*matrix)]


def residue_counts(values):
    counts = Counter(entry % 3 for entry in values)
    return tuple(counts[entry] for entry in range(3))


def coordinates(a, b):
    """Return labels in F3^11 with form diag(2(I+J), 2)."""
    eye = [[int(i == j) for i in range(SIZE)] for j in range(SIZE)]
    fourier = [[(2 * entry + 2) % 3 for entry in col] for col in transpose(a)]
    chirp = [[(2 * entry + 1) % 3 for entry in col] for col in transpose(b)]
    offset = [2 * x - y for x, y in zip(eye[0], fourier[0])]

    def project(vector):
        # Fix coordinate ten (zero-based) to zero modulo the all-ones line.
        assert sum(vector) % 3 == 0
        return tuple((entry - vector[10]) % 3 for entry in vector[:10]) + (0,)

    return (
        [project([x - y for x, y in zip(label, eye[0])]) for label in eye],
        [project([x - y for x, y in zip(label, fourier[0])]) for label in fourier],
        [project([x + y for x, y in zip(label, offset)]) for label in chirp],
    )


def inner(x, y, sign):
    """The form on the quotient, with the final coordinate orthogonal."""
    dense_part = sum(x[i] * y[i] for i in range(10))
    dense_part += sum(x[:10]) * sum(y[:10])
    return 2 * sign * (dense_part + x[10] * y[10]) % 3


def assert_log_hadamard(test, matrix):
    for i, j in product(range(SIZE), repeat=2):
        if i != j:
            test.assertEqual(residue_counts(x - y for x, y in zip(matrix[i], matrix[j])),
                             (4, 4, 4))


class OptimalTernaryEmbedding(unittest.TestCase):
    def test_reference_phase_pair_and_cycle(self):
        a, b, h = map(phase_matrix, PHASE_WORDS)
        for matrix in (a, b, h):
            assert_log_hadamard(self, matrix)
        for i, l in product(range(SIZE), repeat=2):
            counts = residue_counts(b[j][l] - a[j][i] - h[i][l]
                                    for j in range(SIZE))
            self.assertEqual(counts, (4, 2, 6))

    def test_required_gram_identities(self):
        a, b, h = map(phase_matrix, PHASE_WORDS)
        for i, j in product(range(SIZE), repeat=2):
            self.assertEqual(sum(a[u][i] * a[u][j] for u in range(SIZE)) % 3,
                             (2 + (i == j)) % 3)
            self.assertEqual(sum(b[u][i] * b[u][j] for u in range(SIZE)) % 3,
                             (2 + (i == j)) % 3)
            self.assertEqual(sum(a[u][i] * b[u][j] for u in range(SIZE)) % 3,
                             (h[i][j] + 2) % 3)

    def test_all_form_signs_and_slopes(self):
        a, b, _ = map(phase_matrix, PHASE_WORDS)
        x_labels, y_base, z_base = coordinates(a, b)
        for sign, slope in product((1, -1), repeat=2):
            y_labels = [tuple(slope * value for value in label) for label in y_base]
            z_labels = [tuple(slope * value for value in label) for label in z_base]
            for labels in (x_labels, y_labels, z_labels):
                self.assertEqual(len(set(labels)), SIZE)
            def q(vector):
                return inner(vector, vector, sign)

            first = [[inner(x, y, sign) for y in y_labels] for x in x_labels]
            second = [[slope * q(x) + inner(x, z, sign) for z in z_labels]
                      for x in x_labels]
            third = [[-slope * q(tuple(a - b for a, b in zip(z, y)))
                      for z in z_labels] for y in y_labels]
            for matrix in (first, second, third):
                assert_log_hadamard(self, matrix)
            unit = sign * slope
            expected = (4, 6, 2) if unit == 1 else (4, 2, 6)
            for i, l in product(range(SIZE), repeat=2):
                self.assertEqual(residue_counts(first[i][j] + third[j][l] - second[i][l]
                                                for j in range(SIZE)), expected)


if __name__ == "__main__":
    unittest.main()
