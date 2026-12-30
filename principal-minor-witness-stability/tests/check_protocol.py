"""Checks conference orbit averaging and the modeled sampling calculation."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from itertools import product
from math import log, sqrt
from unittest import TestCase

S = (
    (0, 1, 1, 1),
    (-1, 0, 1, -1),
    (-1, -1, 0, 1),
    (-1, 1, -1, 0),
)


class ProtocolTests(TestCase):
    def test_generators_preserve_the_witness_and_ordered_pairs(self):
        generators = (((0, 2, 3, 1), (1, 1, 1, 1)),
                      ((1, 0, 3, 2), (1, -1, -1, 1)))
        for inverse, signs in generators:
            for i, j in product(range(4), repeat=2):
                self.assertEqual(signs[i] * signs[j] * S[inverse[i]][inverse[j]], S[i][j])
        orbit = {(0, 1)}
        for _ in range(12):
            orbit |= {(permutation[i], permutation[j])
                      for i, j in orbit for permutation, _ in generators}
        self.assertEqual(orbit, {(i, j) for i, j in product(range(4), repeat=2) if i != j})

    def test_constructive_models_and_finite_sample_bound(self):
        examples = (
            (2, 1 / sqrt(2), -1j / sqrt(6), True, 1 / sqrt(6)),
            (3, sqrt(5 / 8), -1j / sqrt(8), True, sqrt(15) / 12),
            (3, sqrt(5 / 8), 1 / sqrt(8), False, (sqrt(15) + 1) / 12),
        )
        for k, first, rest, conference, expected in examples:
            amplitudes = (sqrt(k) * first, rest, rest, rest)
            self.assertAlmostEqual(sum(abs(x) ** 2 for x in amplitudes) / k, 3 / 4)
            score = sum(
                complex(amplitudes[i]).conjugate() * (1j * S[i][j] if conference else 1) * amplitudes[j]
                for i, j in product(range(4), repeat=2) if i != j
            )
            self.assertAlmostEqual(score.real / (3 * k), expected)
            self.assertAlmostEqual(score.imag, 0)
        shift = sqrt(3 / 5)
        margin = sqrt(log(20) * (shift ** 2 + 12) / 3000)
        gap = 6 / 5 - 5 * shift / 4
        self.assertGreater(gap, 2 * margin)
