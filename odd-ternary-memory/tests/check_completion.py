# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact certificates for the fixed ternary memory-12 circulant phases."""

from collections import Counter
from itertools import product
import unittest


GROUP = tuple(product(range(6), range(2)))
BIT_PAIRS = tuple(product(range(2), repeat=2))
PHASE_WORDS = ("011022101000", "020211022000", "001001220101")
SECTOR_CROSS_ROWS = (
    ((2, 2, 1), (1, 1, 2), (2, 1, 1)),
    ((0, 2, 0), (2, 0, 0), (0, 0, 2)),
    ((0, 0, 1), (0, 0, 2), (1, 0, 0)),
    ((1, 0, 0), (0, 1, 0), (0, 2, 0)),
)


def difference(right, left):
    return ((right[0] - left[0]) % 6, (right[1] - left[1]) % 2)


def character(bits, label):
    return (-1)**(bits[0]*label[0] + bits[1]*label[1])


def phase_tables():
    return tuple(dict(zip(GROUP, map(int, word))) for word in PHASE_WORDS)


def circulant(entries):
    size = len(entries)
    return [[entries[(j-i) % size] for j in range(size)] for i in range(size)]


def diagonals(matrix):
    """Congruence diagonalization of a symmetric matrix over F3."""
    current = [row[:] for row in matrix]
    pivots = []
    while current:
        size = len(current)
        pivot = next((i for i in range(size) if current[i][i]), None)
        if pivot is None:
            pair = next(((i, j) for i in range(size)
                         for j in range(i+1, size) if current[i][j]), None)
            if pair is None:
                break
            pivot, other = pair
            for j in range(size):
                current[pivot][j] = (current[pivot][j] + current[other][j]) % 3
            for row in current:
                row[pivot] = (row[pivot] + row[other]) % 3
        scalar = current[pivot][pivot]
        pivots.append(scalar)
        remaining = [i for i in range(size) if i != pivot]
        current = [[(current[i][j]
                     - scalar * current[i][pivot] * current[pivot][j]) % 3
                    for j in remaining] for i in remaining]
    return tuple(pivots)


def rank_and_phase(matrix):
    pivots = diagonals(matrix)
    return len(pivots), (len(pivots) + 2*pivots.count(2)) % 4


def evaluate_sector_cross_rows(tables, bits):
    """Partial character transform, with C3 left in its original basis."""
    return tuple(
        tuple(sum(character(bits, label) * multiplier * table[label]
                  for label in GROUP if label[0] % 3 == i) % 3
              for i in range(3))
        for table, multiplier in zip(tables, (1, 1, 2))
    )


def gram_from_rows(cross_rows, within_row):
    """Common within-setting circulant, prescribed distinct cross blocks."""
    local_size = len(within_row)
    matrix = [[0]*(3*local_size) for _ in range(3*local_size)]
    for i in range(3):
        for x, y in product(range(local_size), repeat=2):
            matrix[i*local_size+x][i*local_size+y] = within_row[(y-x) % local_size]
    for (i, j), entries in zip(((0, 1), (0, 2), (1, 2)), cross_rows):
        for x, y in product(range(local_size), repeat=2):
            r, c = i*local_size+x, j*local_size+y
            matrix[r][c] = matrix[c][r] = entries[(y-x) % local_size]
    return matrix


def label_gram(within_pairs):
    cross = tuple(
        tuple(multiplier*table[label] % 3 for label in GROUP)
        for table, multiplier in zip(phase_tables(), (1, 1, 2))
    )
    within = {
        label: sum(character(bits, label)*pair[label[0] % 3 != 0]
                   for bits, pair in zip(BIT_PAIRS, within_pairs)) % 3
        for label in GROUP
    }
    matrix = [[0]*36 for _ in range(36)]
    for setting in range(3):
        for i, j in product(range(12), repeat=2):
            matrix[12*setting+i][12*setting+j] = within[difference(GROUP[j], GROUP[i])]
    for (a, b), entries in zip(((0, 1), (0, 2), (1, 2)), cross):
        values = dict(zip(GROUP, entries))
        for i, j in product(range(12), repeat=2):
            row, col = 12*a+i, 12*b+j
            matrix[row][col] = matrix[col][row] = values[difference(GROUP[j], GROUP[i])]
    return matrix


class CompletionChecks(unittest.TestCase):
    def test_phase_tables(self):
        first, second, third = phase_tables()
        for table in (first, second):
            for shift in GROUP[1:]:
                counts = Counter(
                    (table[difference(u, shift)] - table[u]) % 3 for u in GROUP
                )
                self.assertEqual(tuple(counts[i] for i in range(3)), (4, 4, 4))
        expected = ((4, 2, 6), (6, 4, 2), (2, 6, 4))
        for shift in GROUP:
            counts = Counter(
                (second[difference(u, shift)] - first[u]) % 3 for u in GROUP
            )
            opposite_shift = difference((0, 0), shift)
            self.assertEqual(tuple(counts[i] for i in range(3)),
                             expected[third[opposite_shift]])

    def test_four_character_sectors_and_forced_completion(self):
        for index, bits in enumerate(BIT_PAIRS):
            cross = evaluate_sector_cross_rows(phase_tables(), bits)
            self.assertEqual(cross, SECTOR_CROSS_ROWS[index])
            self.assertTrue(all(sum(row) % 3 != 0 for row in cross))
            within = (1, 2, 2) if index == 0 else (2, 0, 0)
            self.assertEqual(rank_and_phase(gram_from_rows(cross, within)), (3, 1))
        forced = label_gram(((1, 2), (2, 0), (2, 0), (2, 0)))
        self.assertEqual(rank_and_phase(forced), (12, 0))
        self.assertEqual({forced[i][i] for i in range(36)}, {1})

    def test_optimal_ambient_witness(self):
        pairs = ((1, 2), (2, 0), (0, 1), (0, 1))
        for i, pair in enumerate(pairs):
            within = (pair[0], pair[1], pair[1])
            matrix = gram_from_rows(SECTOR_CROSS_ROWS[i], within)
            self.assertEqual(rank_and_phase(matrix), (3, 1) if i < 2 else (4, 0))
        gram = label_gram(pairs)
        self.assertEqual(rank_and_phase(gram), (14, 2))
        self.assertTrue(all(gram[i][i] == 0 for i in range(36)))
        self.assertEqual(len({tuple(row) for row in gram}), 36)
        extended = [row+[0] for row in gram] + [[0]*36+[1]]
        self.assertEqual(rank_and_phase(extended), (15, 3))

    def test_rank_thirteen_algebraic_witness(self):
        gram = label_gram(((1, 2), (2, 0), (1, 2), (2, 0)))
        self.assertEqual(rank_and_phase(gram), (13, 1))
        self.assertTrue(all(gram[i][i] == 0 for i in range(36)))


if __name__ == "__main__":
    unittest.main()
