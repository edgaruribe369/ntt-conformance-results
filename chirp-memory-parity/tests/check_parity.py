"""Verify small cyclic chirp examples using exact and numerical arithmetic."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from cmath import exp
from itertools import combinations, product
from math import isqrt, log, pi, sqrt
from unittest import TestCase


def root_sum(exponents, prime, dimension):
    """Canonical integer coordinates in the prime-power cyclotomic ring."""
    step = dimension // prime
    counts = [0] * dimension
    for exponent in exponents:
        counts[exponent % dimension] += 1
    # Eliminate each term of degree (prime-1)*step or above using Phi.
    return tuple(counts[index] - counts[index % step + dimension - step]
                 for index in range(dimension - step))


def pair_unitary(rows, columns, phase, prime, dimension):
    """Check column orthogonality for a square matrix of scaled roots."""
    return all(not any(root_sum(
        (phase(row, right) - phase(row, left) for row in rows),
        prime, dimension))
        for left, right in combinations(columns, 2))


def pair_phases(slope, dimension):
    inverse = pow(4 * slope, -1, dimension)
    return (
        lambda x, y: x * y,
        lambda x, z: slope * x * x + x * z,
        lambda y, z: -inverse * (z - y) ** 2,
    )


def direct_cycle_exponents(x, z, intermediate, slope, dimension):
    """Multiply transitions using the original chirp vectors."""
    return (x * y + slope * t * t + (z - y) * t
            for y, t in product(intermediate, range(dimension)))


def inner(left, right):
    return sum(a.conjugate() * b for a, b in zip(left, right))


def accepted_vectors(dimension, labels, slopes):
    """Construct the product vectors for the scaled-label strategy."""
    rank = len(labels)
    yield tuple(tuple(complex(x == label and b == index)
                      for x, b in product(range(dimension), range(rank)))
                for index, label in enumerate(labels))
    for slope in slopes:
        setting = []
        for label in labels:
            phases = [exp(2j * pi * ((slope * x * x + label * x) % dimension)
                          / dimension) for x in range(dimension)]
            setting.append(tuple(phases[x] * phases[labels[b]].conjugate()
                                 / sqrt(dimension * rank)
                                 for x, b in product(range(dimension), range(rank))))
        yield tuple(setting)


class ChirpParityChecks(TestCase):
    def test_pairwise_but_not_triple_in_dimension_27(self):
        prime = 3
        dimension = 27
        slope = 1
        labels = tuple(u + 9 * v for u, v in product(range(3), repeat=2))
        for phase in pair_phases(slope, dimension):
            self.assertTrue(pair_unitary(labels, labels, phase, prime, dimension))
        self.assertEqual(3 * len(labels), dimension)

        # The example's completed-square sum is exactly 3. Check separately
        # that the direct transition product has nonzero imaginary phase.
        exponents = tuple(-pow(4 * slope, -1, dimension) * y * y for y in labels)
        self.assertEqual(root_sum(exponents, prime, dimension),
                         root_sum([0] * 3, prime, dimension))
        direct = tuple(direct_cycle_exponents(0, 0, labels, slope, dimension))
        self.assertTrue(any(root_sum(direct, prime, dimension)))
        self.assertFalse(any(root_sum(direct + tuple(-e for e in direct),
                                       prime, dimension)))

    def test_exact_compatible_scaled_label_constructions(self):
        for prime, depth, rank_power, slope in ((3, 3, 1, 1), (3, 3, 1, 2),
                                                (5, 3, 1, 2), (3, 4, 2, 2)):
            dimension = prime ** depth
            rank = prime ** rank_power
            scale = prime ** ((depth - rank_power) // 2)
            labels = tuple(scale * i for i in range(rank))
            multiplier = isqrt(rank * dimension)
            self.assertEqual(multiplier ** 2, rank * dimension)
            for phase in pair_phases(slope, dimension):
                self.assertTrue(pair_unitary(labels, labels, phase, prime, dimension))
            for x, z in product(labels, repeat=2):
                actual = direct_cycle_exponents(x, z, labels, slope, dimension)
                expected = [slope * x * x + x * z] * multiplier
                self.assertEqual(root_sum(actual, prime, dimension),
                                 root_sum(expected, prime, dimension))

    def test_real_gauss_factor_does_not_remove_center_digit_obstruction(self):
        prime = 5
        dimension = 125
        labels = tuple(u + 25 * v for u, v in product(range(5), repeat=2))
        for phase in pair_phases(1, dimension):
            self.assertTrue(pair_unitary(labels, labels, phase, prime, dimension))
        inverse = pow(4, -1, dimension)
        # x = z = 4 generates the midpoint mismatch t = z + 2*x = 12.
        actual = root_sum((-inverse * (y - 12) ** 2 for y in labels),
                          prime, dimension)
        self.assertEqual(actual, root_sum([100] * 5, prime, dimension))
        self.assertNotEqual(actual, root_sum([0] * 5, prime, dimension))

    def test_exhaustive_dimension_nine_rank_three_pair_obstruction(self):
        prime = 3
        dimension = 9
        labels = tuple(combinations(range(dimension), 3))
        position_fourier, position_chirp, fourier_chirp = pair_phases(1, dimension)
        possible_pairs = 0
        for position in labels:
            fourier = [active for active in labels
                       if pair_unitary(position, active, position_fourier,
                                       prime, dimension)]
            chirp = [active for active in labels
                     if pair_unitary(position, active, position_chirp,
                                     prime, dimension)]
            possible_pairs += len(fourier) + len(chirp)
            for left, right in product(fourier, chirp):
                self.assertFalse(pair_unitary(left, right, fourier_chirp,
                                              prime, dimension))
        self.assertGreater(possible_pairs, 0)

    def test_no_memory_cycle_phase(self):
        dimension = 3
        triple = [
            sum(exp(2j * pi * ((t * t + (z - y) * t + x * y - x * x - x * z)
                              % dimension) / dimension) for t in range(dimension))
            / sqrt(dimension)
            for x, y, z in product(range(dimension), repeat=3)
        ]
        self.assertAlmostEqual(max(phase.real for phase in triple), sqrt(3) / 2)
        self.assertTrue(all(abs(abs(phase) - 1) < 1e-12 for phase in triple))

    def test_noiseless_score_and_modeled_sampling_margin(self):
        dimension = 27
        labels = (0, 3, 6)
        rank = len(labels)
        for slopes in ((0, 1), (0, 1, 2)):
            accepted = tuple(accepted_vectors(dimension, labels, slopes))
            direction = tuple(sum(entries)
                              for entries in zip(*(v for a in accepted for v in a)))
            norm = sqrt(inner(direction, direction).real)
            state = tuple(entry / norm for entry in direction)
            scores = [sum(abs(inner(vector, state)) ** 2 for vector in a)
                      for a in accepted]
            expected = (1 + (len(accepted) - 1) / 3) / len(accepted)
            for probability in scores:
                self.assertAlmostEqual(probability, expected)
            for i, j in product(range(rank), repeat=2):
                marginal = inner(state[i::rank], state[j::rank])
                self.assertAlmostEqual(marginal, (i == j) / rank)

        null_cap = (1 + 2 * sqrt(2 / dimension)) / 3
        gap = 5 / 9 - null_cap
        margin = sqrt(log(20) / (2 * 4000))
        self.assertGreater(gap, 0.04)
        self.assertLess(margin, 0.02)
        self.assertGreater(gap, 2 * margin)

    def test_unequal_basis_weights(self):
        accepted = tuple(accepted_vectors(27, (0, 3, 6), (0, 1)))
        ratio = (sqrt(5) - 1) / 4
        principal_directions = [tuple(sum(entries) for entries in zip(*setting))
                                for setting in accepted]
        direction = tuple(a + ratio * (b + c)
                          for a, b, c in zip(*principal_directions))
        norm = sqrt(inner(direction, direction).real)
        state = tuple(entry / norm for entry in direction)
        weights = (0.5, 0.25, 0.25)
        score = sum(weight * sum(abs(inner(vector, state)) ** 2 for vector in setting)
                    for weight, setting in zip(weights, accepted))
        self.assertAlmostEqual(score, (5 + sqrt(5)) / 12)
