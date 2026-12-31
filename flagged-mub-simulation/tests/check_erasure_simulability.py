# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact certificates for four ternary measurements with flagged erasure.

The phase tables come from the companion preprint Four-Setting Ternary
Chirp Guessing at Optimal Dimension.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import acos, cos, pi, sqrt
import unittest


K = 12
ROOTS = ((1, 0), (0, 1), (-1, -1))
PLUS = ((4, 6, 2), (2, 4, 6), (6, 2, 4))
MINUS = ((4, 2, 6), (6, 4, 2), (2, 6, 4))
FOURTH = (
    "000000111111", "000022222200", "001111110000", "002200220022",
    "010212010212", "011202102120", "012021012021", "012120101202",
    "020112201021", "021021200112", "021201021201", "022110022110",
)


def columns(word):
    group = tuple(product(range(6), range(2)))
    return tuple(tuple(int(word[2*((y-x) % 6)+(t-s) % 2]) for x, s in group)
                 for y, t in group)


def counts(x, y):
    frequencies = Counter((b-a) % 3 for a, b in zip(x, y))
    return tuple(frequencies[h] for h in range(3))


def multiply(left, right):
    a, b = left
    c, d = right
    return a*c-b*d, a*d+b*c-b*d


def overlap_tables(bases):
    """Normalized overlaps, ignoring their common magnitude 1/sqrt(12)."""
    out = {}
    for j, basis in enumerate(bases, 1):
        out[(0, j)] = tuple(tuple((0, basis[y][x]) for y in range(K))
                            for x in range(K))
    for i, j in combinations(range(3), 2):
        positive = (i, j) == (0, 2)
        coset = PLUS if positive else MINUS
        out[(i+1, j+1)] = tuple(
            tuple((1 if positive else -1, coset.index(counts(x, y)))
                  for y in bases[j])
            for x in bases[i])
    return out


def triple_value(tables, settings, labels):
    """72 times the Bargmann invariant, as a pair in Z[omega]."""
    i, j, k = settings
    x, y, z = labels
    left, right, end = tables[(i, j)][x][y], tables[(j, k)][y][z], tables[(i, k)][x][z]
    imaginary = (left[0]+right[0]-end[0]) % 4
    exponent = (left[1]+right[1]-end[1]) % 3
    # i/(12 sqrt(12)) = (1+2 omega)/72.
    return multiply({1: (1, 2), 3: (-1, -2)}[imaginary], ROOTS[exponent])


def projectors(bases):
    """12 times the rank-one projectors, with integer Eisenstein entries."""
    position = [
        tuple(tuple((12*(x == z and y == z), 0) for y in range(K))
              for x in range(K))
        for z in range(K)
    ]
    return [position] + [
        [tuple(tuple(ROOTS[(x-y) % 3] for y in col) for x in col)
         for col in basis]
        for basis in bases
    ]


def matrix_product(left, right):
    columns_right = tuple(zip(*right))
    out = []
    for row in left:
        result = []
        for col in columns_right:
            constant = omega = 0
            for (a, b), (c, d) in zip(row, col):
                constant += a*c-b*d
                omega += a*d+b*c-b*d
            result.append((constant, omega))
        out.append(result)
    return out


def zero_matrix():
    return [[(0, 0)]*K for _ in range(K)]


def add_into(total, matrix):
    for total_row, row in zip(total, matrix):
        for index, (a, b) in enumerate(row):
            c, d = total_row[index]
            total_row[index] = (a+c, b+d)


class ErasureSimulabilityChecks(unittest.TestCase):
    def test_phase_histograms_and_operator_moments(self):
        bases = (columns("011022101000"), columns("020211022000"),
                 tuple(tuple(map(int, word)) for word in FOURTH))
        for basis in bases:
            for x, y in combinations(basis, 2):
                self.assertEqual(counts(x, y), (4, 4, 4))
        overlaps = overlap_tables(bases)
        numerators = projectors(bases)
        for settings in combinations(range(4), 3):
            moments = [zero_matrix() for _ in range(3)]
            histograms = [Counter() for _ in range(3)]
            for labels in product(range(K), repeat=3):
                a, b = triple_value(overlaps, settings, labels)
                real = 2*a-b  # 144 times the real Bargmann invariant.
                self.assertIn(real, (-3, 0, 3))
                for omitted, histogram in enumerate(histograms):
                    endpoints = labels[:omitted]+labels[omitted+1:]
                    histogram[(endpoints, real)] += 1
                if real != -3:
                    continue
                total = zero_matrix()
                for setting, label in zip(settings, labels):
                    add_into(total, numerators[setting][label])
                squared = matrix_product(total, total)
                cubed = matrix_product(squared, total)
                for moment, contribution in zip(moments, (total, squared, cubed)):
                    add_into(moment, contribution)
            for histogram in histograms:
                self.assertEqual(len(histogram), 3*K**2)
                for (_, real), frequency in histogram.items():
                    self.assertEqual(frequency, {-3: 2, 0: 4, 3: 6}[real])
            for power, (moment, scale) in enumerate(zip(moments, (72, 84, 105)), 1):
                for i, j in product(range(K), repeat=2):
                    self.assertEqual(moment[i][j], (scale*K**power*(i == j), 0))

    def test_rank_two_exclusion_and_simple_rank_three_certificate(self):
        eta = Q(83, 324)
        difference = 2/(4*eta)-1
        self.assertGreater(difference, 0)
        self.assertLess(difference**2, Q(11, 12))
        alpha, delta = Q(9, 20), Q(1037, 1000)
        self.assertGreater(delta**2, 4*alpha**2/K)
        determinant = delta**3 - 3*delta*alpha**2/K - alpha**3/24
        self.assertGreater(determinant, delta**2-alpha**2/K)
        self.assertEqual(1/(4*(delta-2*alpha/K)), Q(125, 481))
        self.assertGreater(Q(125, 481), eta)

    def test_exact_rank_three_threshold_bracket(self):
        determinant, e2 = Q(17, 24), Q(11, 4)

        def det_radical(value):
            return ((value**2-3)**2/4-e2)/(2*value)

        lower, upper = Q(2922, 1000), Q(2923, 1000)
        self.assertGreater(det_radical(lower), 0)
        self.assertLess(det_radical(lower)**2, determinant)
        self.assertGreater(det_radical(upper)**2, determinant)
        self.assertGreater(9/(4*upper**2), Q(83, 324))
        phase = acos(-sqrt(3)/2)
        roots = [1 + 2*cos((phase+2*pi*j)/3)/sqrt(12) for j in range(3)]
        total = sum(sqrt(root) for root in roots)
        self.assertAlmostEqual(9/(4*total**2), 0.2635144016975385, places=13)


if __name__ == "__main__":
    unittest.main(verbosity=2)
