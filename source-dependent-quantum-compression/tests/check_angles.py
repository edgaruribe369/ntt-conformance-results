"""Independent checks of mixed-source compression with a finite flag alphabet."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from cmath import exp
from fractions import Fraction as F
from math import isclose, pi, sqrt
from random import Random
from unittest import TestCase, main


def two_flag_root(probabilities, b):
    m = len(probabilities)
    common = max(0, 2 * b - m)
    pairs = b - common
    return sum(probabilities[:common]) + sum(
        sqrt(a * a + c * c) for a, c in zip(
            probabilities[common:common + pairs],
            reversed(probabilities[common + pairs:common + 2 * pairs]),
        )
    )


class SourceFormulaChecks(TestCase):
    def test_two_flag_closed_formula_for_ordered_principal_angle_pairs(self):
        rng = Random(20261230)
        for m in range(2, 14):
            weights = sorted((rng.randrange(1, 20) for _ in range(m)), reverse=True)
            probabilities = [F(weight, sum(weights)) for weight in weights]
            for b in range(1, m + 1):
                common = max(0, 2 * b - m)
                pairs = b - common
                a = probabilities[common:common + pairs]
                c = list(reversed(probabilities[common + pairs:common + 2 * pairs]))
                optimum = two_flag_root(probabilities, b)
                angles = [(x * x - y * y) / (x * x + y * y) for x, y in zip(a, c)]
                self.assertEqual(angles, sorted(angles, reverse=True))
                achieved = sum(probabilities[:common]) + sum(
                    float(x) * sqrt((1 + t) / 2) + float(y) * sqrt((1 - t) / 2)
                    for x, y, t in zip(a, c, angles)
                )
                self.assertTrue(isclose(achieved, optimum))
                for _ in range(10):
                    random_angles = sorted((rng.random() for _ in range(pairs)), reverse=True)
                    score = sum(probabilities[:common]) + sum(
                        float(x) * sqrt((1 + t) / 2) + float(y) * sqrt((1 - t) / 2)
                        for x, y, t in zip(a, c, random_angles)
                    )
                    self.assertLessEqual(score, optimum + 1e-12)

    def test_qutrit_diagonal_instrument_and_strict_two_flag_gap(self):
        p, q, r = F(3, 8), F(3, 8), F(2, 8)
        a, c = F(9, 13), F(4, 13)
        self.assertEqual(a + c, 1)
        # The decoded Kraus operators are diag(sqrt(a), 1, 0), diag(sqrt(c), 0, 1).
        measured = (p * sqrt(a) + q) ** 2 + (p * sqrt(c) + r) ** 2
        self.assertTrue(isclose(measured, (3 + sqrt(13)) ** 2 / 64))
        self.assertTrue(isclose(measured, two_flag_root((p, q, r), 2) ** 2))
        self.assertLess(F(5, 8), measured)
        self.assertLess(measured, F(11, 16))

    def test_three_rank_one_complements_attain_unlimited_spectrum(self):
        deficit = [F(2, 11), F(2, 11), F(7, 11)]
        rows = [
            [sqrt(value) * exp(2j * pi * s * j / 3) for j, value in enumerate(deficit)]
            for s in range(3)
        ]
        for row in rows:
            self.assertAlmostEqual(sum(abs(x) ** 2 for x in row), 1)
        for i in range(3):
            for j in range(3):
                average = sum(row[i] * row[j].conjugate() for row in rows) / 3
                self.assertAlmostEqual(average.real, deficit[i] if i == j else 0)
                self.assertAlmostEqual(average.imag, 0)
        probabilities = (F(3, 8), F(3, 8), F(2, 8))
        unlimited = sum(p * sqrt(1 - d) for p, d in zip(probabilities, deficit)) ** 2
        self.assertTrue(isclose(unlimited, F(11, 16)))


if __name__ == "__main__":
    main()
