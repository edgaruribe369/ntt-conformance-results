"""Independent checks of finite cyclic Fourier guessing constructions."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from cmath import exp
from itertools import combinations, product
from math import cos, pi, sqrt
from unittest import TestCase


def valuation(value, prime):
    level = 0
    while value % prime == 0:
        value //= prime
        level += 1
    return level


def difference_levels(labels, prime):
    return {valuation(abs(i - j), prime) for i, j in combinations(labels, 2)}


def cyclotomic_zero(labels, prime, depth):
    """Check cancellation against a primitive prime-power root exactly."""
    prefix = prime ** (depth - 1)
    counts = [0] * (prime * prefix)
    for label in labels:
        counts[label % len(counts)] += 1
    return all(
        all(counts[i] == counts[i + j * prefix] for j in range(1, prime))
        for i in range(prefix)
    )


def spectral_pair(rows, cols, prime, exponent):
    return all(
        cyclotomic_zero(cols, prime, exponent - level)
        for level in difference_levels(rows, prime)
    )


def homogeneous(labels, prime, depth):
    levels = difference_levels(labels, prime)
    for t in range(depth):
        prefix = prime ** t
        occupied = {i % prefix for i in labels}
        num_children = [len({(i // prefix) % prime for i in labels if i % prefix == node})
                        for node in occupied]
        if any(children != (prime if t in levels else 1) for children in num_children):
            return False
    return True


def guess_sum(dimension, rows, cols):
    """Compute guesses of the rank-one-overlap state and its Bob marginal."""
    count = len(rows)
    overlap = sqrt(count / dimension)
    matrix = [[0j] * count for _ in range(dimension)]
    prefactor = 1 / sqrt(count * 2 * (1 + overlap))
    for i, row in enumerate(rows):
        for x in range(dimension):
            v = sum(exp(2j * pi * (x - row) * col / dimension)
                    for col in cols) / sqrt(dimension * count)
            matrix[x][i] = ((x == row) + v) * prefactor
    first = sum(abs(matrix[row][i]) ** 2 for i, row in enumerate(rows))
    second = 0
    for col in cols:
        projection = sum(
            matrix[x][i] * exp(2j * pi * (row - x) * col / dimension)
            for x in range(dimension)
            for i, row in enumerate(rows)
        ) / sqrt(dimension * count)
        second += abs(projection) ** 2
    bob = [[sum(matrix[x][i].conjugate() * matrix[x][j]
                for x in range(dimension)) for j in range(count)] for i in range(count)]
    return first + second, bob


class FourierMemoryChecks(TestCase):
    def test_small_prime_power_spectral_pairs_and_reflected_tries(self):
        for prime, depth in ((2, 2), (2, 3), (3, 2), (5, 1)):
            dimension = prime ** depth
            attained = set()
            for size in range(1, dimension + 1):
                options = list(combinations(range(dimension), size))
                for rows, cols in product(options, repeat=2):
                    predicted = (homogeneous(rows, prime, depth)
                                 and homogeneous(cols, prime, depth)
                                 and difference_levels(cols, prime)
                                 == {depth - 1 - t for t in difference_levels(rows, prime)})
                    exact = spectral_pair(rows, cols, prime, depth)
                    self.assertEqual(predicted, exact)
                    if exact:
                        attained.add(size)
            self.assertEqual(attained, {prime ** t for t in range(depth + 1)})

    def test_achieving_states_have_flat_bob_marginal(self):
        # The first row support uses a prefix-dependent last digit.
        examples = ((8, (0, 1, 2, 7), (0, 2, 4, 6)),
                    (12, (0, 1, 2, 3), (0, 3, 6, 9)),
                    (9, (0, 1, 2), (0, 3, 6)))
        for dimension, rows, cols in examples:
            value, bob = guess_sum(dimension, rows, cols)
            self.assertAlmostEqual(value, 1 + sqrt(len(rows) / dimension))
            for i, j in product(range(len(rows)), repeat=2):
                self.assertAlmostEqual(abs(bob[i][j] - (i == j) / len(rows)), 0)

    def test_biased_basis_prior_and_deterministic_endpoint(self):
        for d, k in ((4, 2), (9, 3), (12, 4)):
            root = sqrt(k / d)
            sine = sqrt(1 - root * root)
            for prior in (0.1, 0.25, 0.5, 0.8):
                aa = prior + (1 - prior) * root * root
                bb = (1 - prior) * root * sine
                expected = (1 + sqrt((2 * prior - 1) ** 2
                                     + 4 * prior * (1 - prior) * k / d)) / 2
                second = (expected - aa) / bb
                first = 1 / sqrt(1 + second * second)
                second *= first
                pa = first * first
                pb = (root * first + sine * second) ** 2
                self.assertAlmostEqual(prior * pa + (1 - prior) * pb, expected)

    def test_two_label_projective_overlap_optimum(self):
        for d in range(2, 31):
            phase_values = [1 + abs(exp(1j * pi * q / d).imag) for q in range(1, d)]
            predicted = 2 if d % 2 == 0 else 1 + cos(pi / (2 * d))
            self.assertAlmostEqual(max(phase_values), predicted)


if __name__ == "__main__":
    from unittest import main
    main()
