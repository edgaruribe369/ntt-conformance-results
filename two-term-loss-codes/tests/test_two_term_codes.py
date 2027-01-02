# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact moment and Fock-output checks for two-mode two-term codes."""

from fractions import Fraction
from itertools import combinations
from math import comb, sqrt
import unittest


def logical_words(pairs, mean):
    """Return squared Fock coefficients for the given two-point supports."""
    return [
        {a: Fraction(b - mean, b - a), b: Fraction(mean - a, b - a)}
        for a, b in pairs
    ]


def loss_images(total, words, first, second):
    """Squared output amplitudes for the binomially normalized Kraus map."""
    return [
        {
            (n - first, total - n - second):
                weight * comb(n, first) * comb(total - n, second)
            for n, weight in word.items()
            if n >= first and total - n >= second
        }
        for word in words
    ]


def search_disjoint_pairs(total, dimension, gap):
    """Exhaust endpoints of candidate codes without a common grid assumption."""
    count = 2 * dimension
    slack = gap - 1
    choices = range(total - slack * (count - 1) + 1)
    for reduced in combinations(choices, count):
        endpoints = [a + slack * i for i, a in enumerate(reduced)]
        # Equal variance orders both endpoints in the same direction.
        pairs = list(zip(endpoints[:dimension], endpoints[dimension:]))
        (a, b), (c, d) = pairs[:2]
        numerator = c * d - a * b
        denominator = c + d - a - b
        if not (endpoints[dimension - 1] * denominator < numerator
                < endpoints[dimension] * denominator):
            continue
        variances = {
            (numerator - left * denominator) * (right * denominator - numerator)
            for left, right in pairs
        }
        if len(variances) == 1:
            yield (pairs, Fraction(numerator, denominator),
                   Fraction(variances.pop(), denominator**2))


class TwoTermLossTests(unittest.TestCase):
    def test_minimal_qutrit_in_occupations_separated_by_three(self):
        for total in range(24):
            self.assertEqual(list(search_disjoint_pairs(total, 3, 3)), [])
        self.assertEqual(
            list(search_disjoint_pairs(24, 3, 3)),
            [([(0, 15), (6, 18), (9, 24)], Fraction(12), Fraction(36))],
        )

    def test_minimal_ququart_in_occupations_separated_by_three(self):
        for total in range(35):
            self.assertEqual(list(search_disjoint_pairs(total, 4, 3)), [])
        self.assertEqual(
            list(search_disjoint_pairs(35, 4, 3)),
            [([(0, 22), (7, 25), (10, 28), (13, 35)],
              Fraction(35, 2), Fraction(315, 4))],
        )

    def test_two_loss_knill_laflamme_conditions(self):
        total = 24
        words = logical_words([(0, 15), (6, 18), (9, 24)], 12)
        occupied_outputs = set()
        for losses in range(3):
            probabilities = [Fraction(0) for _ in words]
            for first in range(losses + 1):
                images = loss_images(total, words, first, losses - first)
                norms = [sum(image.values()) for image in images]
                self.assertEqual(norms, [norms[0]] * len(words))
                for i, image in enumerate(images):
                    self.assertFalse(occupied_outputs.intersection(image))
                    occupied_outputs.update(image)
                    probabilities[i] += norms[i]
            self.assertEqual(probabilities, [comb(total, losses)] * len(words))

    def test_three_loss_probabilities_and_fidelity_for_spacing_four(self):
        total = 32
        words = logical_words([(0, 20), (8, 24), (12, 32)], 16)
        occupied_outputs = set()
        table = []
        for first in range(4):
            images = loss_images(total, words, first, 3 - first)
            table.append([sum(image.values()) for image in images])
            for image in images:
                self.assertFalse(occupied_outputs.intersection(image))
                occupied_outputs.update(image)
        self.assertEqual(table, [[1168, 1040, 912], [1056, 1440, 1824],
                                 [1824, 1440, 1056], [912, 1040, 1168]])
        self.assertEqual([sum(column) for column in zip(*table)], [4960] * 3)
        deficit = sum(
            (sqrt(a) - sqrt(b))**2
            for row in table
            for a, b in combinations(row, 2)
        ) / 9
        self.assertAlmostEqual(deficit, 40.088657063874, places=9)
        self.assertAlmostEqual(deficit / comb(total, 3), 0.008082390537, places=11)

    def test_unequal_transmissivities_split_no_loss_probabilities(self):
        words = logical_words([(0, 15), (6, 18), (9, 24)], 12)
        for ratio in (Fraction(1, 2), Fraction(4, 5), Fraction(11, 10)):
            probabilities = [
                sum(weight * ratio**n for n, weight in word.items())
                for word in words
            ]
            expected = sorted(probabilities, reverse=(ratio < 1))
            self.assertEqual(probabilities, expected)
            self.assertEqual(len(set(probabilities)), len(words))


if __name__ == "__main__":
    unittest.main()
