"""Checks the finite phase averaging and the modeled Fourier readout."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from cmath import exp
from math import pi, sqrt
from unittest import TestCase


class MeasurementTests(TestCase):
    def test_seven_phases_separate_operator_weights(self):
        labels = (0, 1, 3)
        weights = [(i - j) % 7 for i in labels for j in labels if i != j]
        self.assertEqual(sorted(weights), list(range(1, 7)))
        for weight in weights:
            average = sum(exp(2j * pi * r * weight / 7) for r in range(7)) / 7
            self.assertAlmostEqual(abs(average), 0)

    def test_fourier_measurement_recovers_coherence(self):
        omega = exp(2j * pi / 3)
        examples = (
            (3 / 8, (7 / 12, 5 / 24, 5 / 24)),
            (3 * exp(1j * pi / 6) / 8, (1 / 3 + sqrt(3) / 8, 1 / 3 - sqrt(3) / 8, 1 / 3)),
        )
        for coherence, expected in examples:
            matrix = [[1 / 3 if i == j else
                       (coherence if (j - i) % 3 == 1 else coherence.conjugate()) / 3
                       for j in range(3)] for i in range(3)]
            recovered = 0j
            for outcome, probability in enumerate(expected):
                measured = sum(
                    omega ** (outcome * (j - i)) * matrix[i][j] / 3
                    for i in range(3) for j in range(3)
                )
                self.assertAlmostEqual(measured.real, probability)
                self.assertAlmostEqual(measured.imag, 0)
                recovered += measured * omega ** -outcome
            self.assertAlmostEqual(abs(recovered - coherence), 0)
