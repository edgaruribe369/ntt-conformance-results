"""Exact checks for the codimension-one label-count example."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from cmath import exp
from fractions import Fraction
from math import pi, sqrt
from unittest import TestCase


class LabelBudgetChecks(TestCase):
    def test_three_labels_saturate_a_four_dimensional_source(self):
        probabilities = tuple(Fraction(x, 23) for x in (8, 6, 5, 4))
        tail_square = sum(p * p for p in probabilities[1:])
        threshold_squared = tail_square / 2
        optimal = (Fraction(1),) + tuple(p * p / threshold_squared for p in probabilities[1:])
        self.assertEqual(optimal, (Fraction(1), Fraction(72, 77),
                                  Fraction(50, 77), Fraction(32, 77)))
        self.assertEqual(sum(optimal), 3)
        self.assertGreaterEqual(probabilities[0] ** 2, threshold_squared)
        deficits = tuple(1 - value for value in optimal[1:])
        self.assertEqual(sum(deficits), 1)
        self.assertTrue(all(value > 0 for value in deficits))
        two_label = (14 + sqrt(41)) / 23
        unlimited = (8 + sqrt(154)) / 23
        self.assertLess(two_label, unlimited)
        for i in range(3):
            for j in range(3):
                actual = sum(sqrt(deficits[i] * deficits[j])
                             * exp(2j * pi * (i - j) * s / 3) for s in range(3)) / 3
                expected = float(deficits[i]) if i == j else 0
                self.assertAlmostEqual(abs(actual - expected), 0)
