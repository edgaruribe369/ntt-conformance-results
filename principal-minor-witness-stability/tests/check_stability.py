"""Independent checks for uniform-minor witnesses and deterministic rounding."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import cmath
from itertools import combinations, permutations, product
from math import cos, pi, sin, sqrt
from random import Random
from unittest import TestCase, main


def parity(order):
    return (-1) ** sum(left > right for left, right in combinations(order, 2))


def minor(matrix, subset):
    return sum(
        parity(order) * multiply(matrix[i][j] for i, j in zip(subset, order))
        for order in permutations(subset)
    ).real


def multiply(values):
    value = 1
    for factor in values:
        value *= factor
    return value


def matrix_from_upper(size, entries):
    matrix = [[0j] * size for _ in range(size)]
    for (i, j), entry in zip(combinations(range(size), 2), entries):
        matrix[i][j] = entry
        matrix[j][i] = entry.conjugate()
    return matrix


def spread(values):
    values = list(values)
    return max(values, default=0) - min(values, default=0)


def minor_spread(matrix, order):
    return spread(minor(matrix, s) for s in combinations(range(len(matrix)), order))


def is_transitive(matrix):
    vertices = range(1, len(matrix))
    out_degrees = {sum(matrix[i][j].imag > 0 for j in vertices) for i in vertices}
    return len(out_degrees) == len(vertices)


def entry_error(original, rounded):
    return max(abs(a-b) for row_a, row_b in zip(original, rounded)
               for a, b in zip(row_a, row_b))


def rounded_witness(matrix):
    size = len(matrix)
    c = matrix[1][2].real
    entries = [matrix[i][j] for i, j in combinations(range(size), 2) if i > 0]
    if is_transitive(matrix):
        imag = abs(matrix[1][2].imag)
        rounded = [complex(c, imag if entry.imag >= 0 else -imag) for entry in entries]
    elif abs(c) >= 0.5:
        rounded = [1 if c >= 0 else -1] * len(entries)
    else:
        rounded = [1j if entry.imag >= 0 else -1j for entry in entries]
    return matrix_from_upper(size, [1] * (size - 1) + rounded)


class UniformMinors(TestCase):
    def test_exhaustive_tournaments(self):
        for size in range(3, 7):
            edge_count = (size - 1) * (size - 2) // 2
            for signs in product((1j, -1j), repeat=edge_count):
                skew = matrix_from_upper(size, [1] * (size - 1) + list(signs))
                four_values = {
                    minor(skew, subset) for subset in combinations(range(size), 4)
                }
                self.assertLessEqual(four_values, {1, 9})
                if size >= 5:
                    self.assertEqual(len(four_values) == 1, is_transitive(skew))
                elif size == 4:
                    self.assertEqual(four_values, {1} if is_transitive(skew) else {9})
                ordered_or_obstructed = matrix_from_upper(
                    size, [1] * (size - 1) + [0.6 + s * 0.8 for s in signs]
                )
                self.assertEqual(
                    minor_spread(ordered_or_obstructed, 3) <= 1e-12,
                    is_transitive(skew),
                )

    def test_skew_conference_identity(self):
        skew = matrix_from_upper(4, [1] * 3 + [1j, -1j, 1j])
        for i, j in product(range(4), repeat=2):
            self.assertEqual(
                sum(skew[i][a] * skew[a][j] for a in range(4)), 3 * (i == j)
            )

    def test_stability_under_directed_phase_variation(self):
        random = Random(3627)
        for size in range(3, 7):
            edge_count = (size - 1) * (size - 2) // 2
            angle_centres = [0, pi, pi/2, 0.7, 2.5]
            for centre in angle_centres:
                for iteration in range(35):
                    signs = [(-1 if random.random() < 0.5 else 1)
                             if iteration % 2 else 1 for _ in range(edge_count)]
                    entries = [cmath.exp(1j * sign * (centre + random.uniform(-1e-6, 1e-6)))
                               for sign in signs]
                    matrix = matrix_from_upper(size, [1] * (size - 1) + entries)
                    delta = max(minor_spread(matrix, 3)/2, minor_spread(matrix, 4))
                    if delta > 1/1000:
                        continue
                    rounded = rounded_witness(matrix)
                    self.assertLessEqual(entry_error(matrix, rounded), 4*sqrt(delta) + 2e-12)
                    for order in range(2, size):
                        self.assertLessEqual(minor_spread(rounded, order), 2e-12)

    def test_sharp_exponent_cycle(self):
        for t in (0.1, 0.05, 0.01, 0.002):
            u = cmath.exp(1j*t)
            matrix = matrix_from_upper(4, [1, 1, 1, u, u.conjugate(), u])
            delta = minor_spread(matrix, 3)/2
            self.assertAlmostEqual(delta, 4*cos(t)*sin(t)**2)
            lower_ordered = abs(sin(3*t)-sin(t))/6
            lower_exceptional = cos(t)/3
            self.assertGreater(min(lower_ordered, lower_exceptional), 0.15*sqrt(delta))


if __name__ == "__main__":
    main()
