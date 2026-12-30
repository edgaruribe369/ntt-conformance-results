"""Independent tests of fixed-return cyclic and ordered-phase profile reductions."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from itertools import combinations, permutations
from math import cos, sin, sqrt, tan
from unittest import TestCase, main


def cmul(left, right):
    a, b = left
    c, d = right
    return a * c - b * d, a * d + b * c


def exact_det(matrix):
    """Leibniz determinant over pairs of Gaussian integers."""
    real = imag = 0
    dimension = len(matrix)
    for perm in permutations(range(dimension)):
        inversions = sum(perm[i] > perm[j] for i in range(dimension)
                         for j in range(i + 1, dimension))
        term = ((-1) ** inversions, 0)
        for i, j in enumerate(perm):
            term = cmul(term, matrix[i][j])
        real += term[0]
        imag += term[1]
    return real, imag


def polynomial(counts, shift, phase_cos):
    """Characteristic coefficients in ascending degree."""
    n = len(counts)
    elementary = [1] + [0] * n
    for i, count in enumerate(counts):
        for order in range(i + 1, 0, -1):
            elementary[order] += count * elementary[order - 1]
    # Ordered-phase minors satisfy the two-root recurrence, including phase ±1.
    minors = [1, shift]
    root_sum = 2 * (shift - phase_cos)
    root_product = shift ** 2 - 2 * shift * phase_cos + 1
    for order in range(2, n + 1):
        minors.append(root_sum * minors[-1] - root_product * minors[-2])
    return list(reversed([(-1) ** j * elementary[j] * minors[j]
                          for j in range(n + 1)]))


def evaluate(coefficients, x):
    value = 0
    for coefficient in reversed(coefficients):
        value = coefficient + x * value
    return value


def top_root(counts, shift, phase_cos):
    """Bisection by positive leading minors of t I minus the Hermitian block."""
    polys = [polynomial(counts[:i], shift, phase_cos)
             for i in range(1, len(counts) + 1)]
    bound = (abs(shift) + len(counts)) * max(counts) + 1
    low, high = -bound, bound
    for _ in range(41):
        t = (low + high) / 2
        if all(evaluate(poly, t) > 0 for poly in polys):
            high = t
        else:
            low = t
    return high


def sorted_compositions(total, dimension, minimum=1):
    if dimension == 1:
        if total >= minimum:
            yield (total,)
        return
    for first in range(minimum, total // dimension + 1):
        for rest in sorted_compositions(total - first, dimension - 1, first):
            yield (first, *rest)


def profiles(total, dimension):
    for ones in range(dimension):
        survivors = dimension - ones
        yield (1,) * ones + tuple(
            (total - ones + i) // survivors for i in range(survivors)
        )


class OrderedProfileTests(TestCase):
    def test_ordered_principal_minors_and_charpoly_exact(self):
        # K has (3+4i)/5 above the diagonal. Integer scale 5 clears denominators.
        counts = (2, 5, 1, 4, 3)
        shift, t = 2, 9
        for size in range(1, 6):
            for sites in combinations(counts, size):
                matrix = [
                    [(5 * (t - shift * count), 0) if i == j
                     else (-3 * count, (-4 if i < j else 4) * count)
                     for j in range(size)]
                    for i, count in enumerate(sites)
                ]
                direct = exact_det(matrix)
                expected = 5 ** size * evaluate(polynomial(sites, shift, F(3, 5)), t)
                self.assertEqual(direct, (expected, 0))

    def test_profile_maximum_against_all_occupations(self):
        for dimension in range(3, 7):
            for total in range(dimension + 3, dimension + 9):
                all_counts = list(sorted_compositions(total, dimension))
                for shift, cosine in [(-1.4, -0.7), (-0.3, 0.0), (0.2, -0.6),
                                      (2 / 3, 0.0), (1.1, 0.6), (2.0, 1.0)]:
                    exact_set = max(top_root(n, shift, cosine) for n in all_counts)
                    reduced = max(top_root(n, shift, cosine)
                                  for n in profiles(total, dimension))
                    self.assertAlmostEqual(exact_set, reduced, places=7)

    def test_every_profile_is_active_for_large_occupation_totals(self):
        total = 10 ** 7
        for dimension in range(3, 8):
            for phase in (0.4, 1.1, 2.2):
                cosine = cos(phase)
                q_values = range(1, dimension + 1)
                heights = [0.0] + [-cosine + sin(phase) / tan(phase / q)
                                     for q in q_values]
                crossings = [0.0] + [q * heights[q + 1] - (q + 1) * heights[q]
                                       for q in range(1, dimension)]
                crossings[0] = crossings[1] + 2.0
                crossings.append(-heights[dimension])
                counts_by_q = [tuple(n / total for n in counts)
                               for counts in reversed(list(profiles(total, dimension)))]
                for q in q_values:
                    shift = (crossings[q - 1] + crossings[q]) / 2
                    heights_at_shift = [top_root(counts, shift, cosine)
                                        for counts in counts_by_q]
                    self.assertGreater(heights_at_shift[q - 1], 0.0)
                    self.assertEqual(max(range(dimension), key=heights_at_shift.__getitem__),
                                     q - 1)

    def test_three_middle_profiles_have_distinct_active_intervals(self):
        choices = [(2, 2, 2), (1, 2, 3), (1, 1, 4)]
        t = F(24, 5)
        polys = [polynomial(n, F(2, 3), F(0)) for n in choices]
        self.assertEqual(tuple(evaluate(poly, t) for poly in polys),
                         (F(208, 3375), -F(764, 1125), F(4208, 3375)))
        for poly in polys:
            derivative = [j * poly[j] for j in range(1, len(poly))]
            second = [j * derivative[j] for j in range(1, len(derivative))]
            self.assertGreater(evaluate(derivative, t), 0)
            self.assertGreater(evaluate(second, t), 0)
        transitions = [(-sqrt(3) + .01, 0), (1 / sqrt(3) - .01, 0),
                       (1 / sqrt(3) + .01, 1),
                       (sqrt(-1 + 2 * sqrt(6) / 3) - .01, 1),
                       (sqrt(-1 + 2 * sqrt(6) / 3) + .01, 2)]
        for shift, expected in transitions:
            observed = max(range(3), key=lambda i: top_root(choices[i], shift, 0))
            self.assertEqual(observed, expected)

    def test_rational_depth_witness(self):
        # k=3, θ where cos θ=3/5, so cos 3θ=−117/125.
        for counts in [(1, 2, 2), (1, 1, 3)]:
            for i in range(1, 4):
                self.assertGreater(
                    evaluate(polynomial(counts[:i], F(1, 4), -F(117, 125)), F(21, 8)), 0
                )
        # The target linear objective is (117+54√3)/80 > 21/8.
        self.assertGreater(3 * 54 ** 2, (80 * F(21, 8) - 117) ** 2)

    def test_depth_example_primal_witnesses(self):
        counts = (4, 1, 1)
        normalized_return = F(sum(n * n for n in counts), 6)
        normalized_real = F(sum(n * counts[(i + 1) % 3]
                                for i, n in enumerate(counts)), 6)
        self.assertEqual((normalized_return / 4, normalized_real / 4),
                         (F(3, 4), F(3, 8)))
        # At λ=1 and θ=0, each k=5 paired block is rank one of trace 7.
        for n in sorted_compositions(7, 3):
            self.assertEqual(polynomial(n, 1, 1), [0, 0, -7, 1])
        self.assertGreater(5 * (F(3, 4) + 2 * F(3, 8)), 7)

        # k=2 states have diagonal (1/2, 1/4, 1/4). Two pure states yield
        # 5/4 and (3/4)e^(iπ/3) for k z; the diagonal state gives zero.
        self.assertEqual((2 * F(1, 2) + 2 * F(1, 4)) / 2, F(3, 4))
        edge_weights = (F(1, 2), F(1, 4), F(1, 2))
        aligned_value = sum(edge_weights)
        twisted_value = edge_weights[0] - edge_weights[1] + edge_weights[2]
        # The pure-state weights are 3/(5√3) and 1/√3.
        self.assertGreater(3, F(8, 5) ** 2)
        real_times_sqrt3 = aligned_value * F(3, 5) + twisted_value / 2
        imag = twisted_value / 2
        self.assertEqual((real_times_sqrt3, imag), (F(9, 8), F(3, 8)))


if __name__ == "__main__":
    main()
