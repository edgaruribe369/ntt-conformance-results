# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Integer certificates for the four-setting extension of the ternary phase triple."""

from collections import Counter
from itertools import product
import unittest

ORDER = 12
F = "011022101000"
G = "020211022000"
H = "001001220101"
PLUS = {(4, 6, 2): 0, (2, 4, 6): 1, (6, 2, 4): 2}
MINUS = {(4, 2, 6): 0, (6, 4, 2): 1, (2, 6, 4): 2}
COMPONENTS = (
    ((1, 4, 6, 8), (2, 3, 5, 10), 0),
    ((13, 18, 19, 22), (14, 17, 20, 21), 7),
    ((11, 16, 23, 26), (12, 15, 24, 25), 9),
)
EXTENSION = (
    "000000111111", "000022222200", "001111110000", "002200220022",
    "010212010212", "011202102120", "012021012021", "012120101202",
    "020112201021", "021021200112", "021201021201", "022110022110",
)
GROUP_ADD = tuple(tuple(2 * ((x // 2 + y // 2) % 6) + ((x + y) % 2)
                        for x in range(ORDER)) for y in range(ORDER))


def phase_columns(word):
    """Columns of the group-developed exponent matrix on C6 x C2."""
    phase = tuple(map(int, word))
    return tuple(tuple(phase[2 * ((y // 2 - x // 2) % 6) + ((y - x) % 2)]
                       for x in range(ORDER)) for y in range(ORDER))


def difference_counts(left, right):
    counts = [0, 0, 0]
    for a, b in zip(left, right):
        counts[(b - a) % 3] += 1
    return tuple(counts)


def normalized_words():
    """Each vector is represented with its first entry equal to zero."""
    for suffix in product(range(3), repeat=ORDER - 1):
        yield (0,) + suffix


def compatible_columns(first_columns, second_columns):
    first_pass = [column for column in normalized_words()
                  if all(difference_counts(left, column) in PLUS for left in first_columns)]
    second_pass = [column for column in first_pass
                   if all(difference_counts(left, column) in MINUS for left in second_columns)]
    return first_pass, second_pass


def quotient_coordinates(vector):
    """Coordinates on the all-ones orthogonal space modulo its radical."""
    if sum(vector) % 3:
        raise ValueError("The vector must be orthogonal to the all-ones line.")
    return tuple((value - vector[10]) % 3 for value in vector[:10]) + (0,)


def coordinates(first_columns, second_columns):
    """The published triple embedded in F3^11 with form diag(2(I+J), 2)."""
    eye = [tuple(int(i == j) for i in range(ORDER)) for j in range(ORDER)]
    first = [tuple((2 * value + 2) % 3 for value in col) for col in first_columns]
    second = [tuple((2 * value + 1) % 3 for value in col) for col in second_columns]
    offset = tuple(2 * x - y for x, y in zip(eye[0], first[0]))
    return (
        [quotient_coordinates(tuple(x - y for x, y in zip(label, eye[0]))) for label in eye],
        [quotient_coordinates(tuple(x - y for x, y in zip(label, first[0]))) for label in first],
        [quotient_coordinates(tuple(x + y for x, y in zip(label, offset))) for label in second],
    )


def pairing(x, y):
    return 2 * (sum(a * b for a, b in zip(x, y)) + sum(x[:10]) * sum(y[:10])) % 3


def norms(ls):
    return [pairing(x, x) for x in ls]


def rephases(first_columns, second_columns, x_labels, y_labels, z_labels):
    """Determine ternary rephasings by the first position vector and Fourier column."""
    y_gauge = [(pairing(x_labels[0], y) - col[0]) % 3
               for y, col in zip(y_labels, first_columns)]
    z_gauge = [(pairing(x_labels[0], x_labels[0]) + pairing(x_labels[0], z) - col[0]) % 3
               for z, col in zip(z_labels, second_columns)]
    x_gauge = [(y_gauge[0] + f - pairing(x, y_labels[0])) % 3
               for x, f in zip(x_labels, first_columns[0])]
    return x_gauge, y_gauge, z_gauge


def fourth_labels(extension_columns, x_gauge, x_norms):
    """Lift the position phase column into the same 10-dimensional quotient."""
    return [quotient_coordinates(tuple(2 * (entry - phase - 2 * norm) % 3
                                       for entry, phase, norm in zip(col, x_gauge, x_norms)))
            for col in extension_columns]


def exponent(s, t, left, right):
    if s is None:
        return (t * pairing(left, left) + pairing(left, right)) % 3
    difference = tuple(x - y for x, y in zip(left, right))
    return (-(t - s) * pairing(difference, difference)) % 3


def exact_cross(left_columns, right_columns, coset):
    return tuple(tuple(coset[difference_counts(left, right)] for left in left_columns)
                 for right in right_columns)


def plus_compatibility_graph():
    """All dephased group-developed words and their positive Gauss edges."""
    words = [x for x in normalized_words()
             if all(difference_counts(x, tuple(x[j] for j in shift)) == (4, 4, 4)
                    for shift in GROUP_ADD[1:])]
    plus = [[] for _ in words]
    for i, j in product(range(len(words)), repeat=2):
        x, y = words[i], words[j]
        if all(difference_counts(x, tuple(y[k] for k in shift)) in PLUS
               for shift in GROUP_ADD):
            plus[i].append(j)
    return words, plus


class FourSettingChecks(unittest.TestCase):
    def test_all_extension_columns_and_graph(self):
        first, second = compatible_columns(phase_columns(F), phase_columns(G))
        self.assertEqual(len(first), 27)
        self.assertEqual(first, second)
        for i, j in product(range(27), repeat=2):
            related = any(i in left + right + (single,) and j in left + right + (single,)
                          for left, right, single in COMPONENTS)
            same_clique = i != j and any(i in clique and j in clique
                                         for left, right, _ in COMPONENTS
                                         for clique in (left, right))
            self.assertEqual(difference_counts(first[i], first[j]) == (4, 4, 4),
                             not related or same_clique)

    def test_group_developed_compatibility_has_no_triangle(self):
        words, plus = plus_compatibility_graph()
        self.assertEqual(len(words), 288)
        self.assertEqual(Counter(map(len, plus)), {0: 144, 24: 144})
        self.assertTrue(all(not plus[j] for neighbors in plus for j in neighbors))

    def test_physical_four_setting_embedding(self):
        first, second, third = map(phase_columns, (F, G, H))
        extension = tuple(tuple(map(int, x)) for x in EXTENSION)
        target = {
            (0, 1): first, (0, 2): second, (0, 3): extension,
            (1, 2): exact_cross(first, second, MINUS),
            (1, 3): exact_cross(first, extension, PLUS),
            (2, 3): exact_cross(second, extension, MINUS),
        }
        self.assertEqual(target[1, 2], third)
        for columns in target.values():
            for j in range(ORDER):
                for k in range(j):
                    self.assertEqual(difference_counts(columns[j], columns[k]), (4, 4, 4))

        x_labels, y_labels, z_labels = coordinates(first, second)
        x_gauge, y_gauge, z_gauge = rephases(first, second, x_labels, y_labels, z_labels)
        new_labels = fourth_labels(extension, x_gauge, norms(x_labels))
        labels = (x_labels, y_labels, z_labels, new_labels)
        gauges = (x_gauge, y_gauge, z_gauge, [0] * ORDER)
        slopes = (None, 0, 1, 2)
        for group in labels:
            self.assertEqual(len(set(group)), ORDER)
        for (i, j), columns in target.items():
            for a, b in product(range(ORDER), repeat=2):
                actual = exponent(slopes[i], slopes[j], labels[i][a], labels[j][b])
                expected = (columns[b][a] + gauges[j][b] - gauges[i][a]) % 3
                self.assertEqual(actual, expected)
        _, complete_candidates = compatible_columns(first, second)
        candidate_labels = fourth_labels(complete_candidates, x_gauge, norms(x_labels))
        self.assertEqual(len(set(candidate_labels)), 27)
        candidate_cross = (
            complete_candidates,
            exact_cross(first, complete_candidates, PLUS),
            exact_cross(second, complete_candidates, MINUS),
        )
        for i in range(3):
            for a, b in product(range(ORDER), range(len(candidate_labels))):
                actual = exponent(slopes[i], 2, labels[i][a], candidate_labels[b])
                expected = (candidate_cross[i][b][a] - gauges[i][a]) % 3
                self.assertEqual(actual, expected)

        # The quotient of the split rank-12 form by one hyperbolic plane is split.
        # Its determinant is 2^10 * (1+10) = 2. The added line gives determinant 1,
        # hence the normalized Gauss phase is i^11 = -i for the full rank-11 form.
        self.assertEqual((pow(2, 10, 3) * 11 * 2) % 3, 1)


if __name__ == "__main__":
    unittest.main(verbosity=2)
