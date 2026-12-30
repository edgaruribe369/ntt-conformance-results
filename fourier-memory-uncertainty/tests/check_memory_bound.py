"""Independent exact/small numerical checks of Fourier-memory equality conditions."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from cmath import exp
from collections import Counter
from itertools import combinations, product
from math import isclose, pi, sqrt
from unittest import TestCase


def subsets_of_size(d, k):
    return list(combinations(range(d), k))


def differences(points, d):
    return {(x - y) % d for x, y in combinations(points, 2)}


def valuation(value, p):
    """Valuation of a nonzero positive integer."""
    count = 0
    while value % p == 0:
        count += 1
        value //= p
    return count


def homogeneous(points, p, depth):
    """Return branching levels if the p-ary residue tree is homogeneous."""
    levels = set()
    for t in range(depth):
        grouped = {}
        for x in points:
            prefix = x % p**t
            grouped.setdefault(prefix, set()).add((x // p**t) % p)
        arities = {len(digits) for digits in grouped.values()}
        if arities == {p}:
            levels.add(t)
        elif arities != {1}:
            return None
    return levels


def is_cyclotomic_zero(points, frequency, p, depth):
    order_depth = depth - valuation(frequency, p)
    prefix_count = p ** (order_depth - 1)
    counts = Counter(x % (p * prefix_count) for x in points)
    return all(len({counts[prefix + digit * prefix_count] for digit in range(p)}) == 1
               for prefix in range(prefix_count))


def root_unity(exponent, d):
    return exp(2j * pi * (exponent % d) / d)


def inner(left, right):
    return sum(x.conjugate() * y for x, y in zip(left, right))


def project_probability(state, vectors):
    return sum(abs(inner(v, state)) ** 2 for v in vectors)


class FourierMemoryChecks(TestCase):
    def test_prime_power_digit_criterion_with_exact_counts_and_fourier_minor(self):
        for p, depth in ((2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (5, 1), (7, 1)):
            d = p ** depth
            for k in range(1, d + 1):
                point_sets = subsets_of_size(d, k)
                data = [(differences(points, d), homogeneous(points, p, depth), set())
                        for points in point_sets]
                for points, (_, _, fourier_zeros) in zip(point_sets, data):
                    for z in range(1, d):
                        exact_zero = is_cyclotomic_zero(points, z, p, depth)
                        complex_sum = sum(root_unity(z * x, d) for x in points)
                        self.assertEqual(abs(complex_sum) < 1e-8, exact_zero)
                        if exact_zero:
                            fourier_zeros.add(z)
                found = False
                for x_diffs, x_levels, _ in data:
                    for _, y_levels, y_zeros in data:
                        spectral = x_diffs <= y_zeros
                        mirrored = (x_levels is not None and y_levels is not None
                                    and {depth - 1 - t for t in x_levels} == y_levels)
                        self.assertEqual(spectral, mirrored)
                        found |= spectral
                self.assertEqual(found, k in {p ** j for j in range(depth + 1)})

    def test_subgroup_strategy_attains_weighted_bound_and_maximal_entanglement(self):
        for k in range(1, 6):
            for quotient in range(1, 5):
                d = k * quotient
                clock_vectors = []
                for x in range(k):
                    clock_vectors.append(tuple(complex(label == x * quotient and u == x)
                                               for label, u in product(range(d), range(k))))
                Fourier_vectors = []
                for freq in range(k):
                    Fourier_vectors.append(tuple(root_unity(freq * label, d)
                                                 * root_unity(-freq * u, k) / sqrt(d * k)
                                                 for label, u in product(range(d), range(k))))
                target_overlap = sqrt(k / d)
                for clock, Fourier in product(clock_vectors, Fourier_vectors):
                    self.assertLess(abs(inner(clock, Fourier) - target_overlap / k), 1e-10)
                uniform_clock = [sum(col) / sqrt(k) for col in zip(*clock_vectors)]
                uniform_Fourier = [sum(col) / sqrt(k) for col in zip(*Fourier_vectors)]
                for weight in (0.21, 0.5, 0.76):
                    optimum = (1 + sqrt((2 * weight - 1) ** 2
                                        + 4 * weight * (1 - weight) * k / d)) / 2
                    alpha, beta = weight * target_overlap, optimum - weight
                    state = [alpha * u + beta * v
                             for u, v in zip(uniform_clock, uniform_Fourier)]
                    norm = sqrt(inner(state, state).real)
                    state = [x / norm for x in state]
                    achieved = (weight * project_probability(state, clock_vectors)
                                + (1 - weight) * project_probability(state, Fourier_vectors))
                    self.assertTrue(isclose(achieved, optimum, abs_tol=1e-11))
                    for i, j in product(range(k), repeat=2):
                        reduced = sum(state[x * k + i] * state[x * k + j].conjugate()
                                      for x in range(d))
                        self.assertLess(abs(reduced - (i == j) / k), 1e-10)

    def test_non_interval_digit_trees_saturate_at_depth_three(self):
        # Branching at levels 0 and 2, with prefix-dependent fixed middle digit.
        x = (0, 4, 3, 7)
        # Levels 0 and 2 are self-mirrored in a depth-three tree.
        y = (2, 6, 1, 5)
        self.assertEqual(homogeneous(x, 2, 3), {0, 2})
        self.assertEqual(homogeneous(y, 2, 3), {0, 2})
        for x0, x1 in combinations(x, 2):
            self.assertLess(abs(sum(root_unity((x0 - x1) * c, 8) for c in y)), 1e-10)

    def test_four_qutrit_fourier_has_rank_six_spectral_pair(self):
        positions = ((0, 0, 0, 0), (0, 1, 1, 2), (1, 0, 2, 2),
                     (1, 2, 0, 1), (2, 2, 1, 0), (2, 1, 2, 1))
        frequencies = ((0, 0, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0),
                       (0, 0, 1, 0), (0, 0, 0, 1), (2, 2, 2, 2))
        for x, y in combinations(positions, 2):
            residues = Counter(sum((i - j) * w for i, j, w in zip(x, y, f)) % 3
                               for f in frequencies)
            self.assertEqual(residues, {0: 2, 1: 2, 2: 2})
        self.assertNotIn(len(positions), {3 ** a for a in range(5)})
