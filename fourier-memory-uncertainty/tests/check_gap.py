"""Local checks of quantitative and sampling examples."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from cmath import exp
from itertools import combinations
from math import cos, log, pi, sqrt
from unittest import TestCase


class GapExamples(TestCase):
    def test_qutrit_qubit_projective_gap_and_robust_certificate(self):
        beta = sqrt(2 / 3)
        sharp = sqrt((2 + sqrt(3)) / 6)
        self.assertAlmostEqual(sharp, beta * cos(pi / 12))
        self.assertGreater(beta, sharp)
        min_defect = min(abs((1 + exp(2j * pi * x * y / 3)) / 2)
                         for x in (1, 2) for y in (1, 2))
        self.assertAlmostEqual(min_defect, 1 / 2)
        gap = min(beta / 4, 1 / (300 * beta),
                  (beta - sharp) / (1 + 864 * beta))
        self.assertGreater(gap, 0)

    def test_ternary_dimension_six_has_uniform_overlap_but_no_two_minor(self):
        labels = ("000000", "001122", "010221", "012012", "022101", "021210")
        for i, j in combinations(range(6), 2):
            self.assertEqual(sorted((int(x) - int(y)) % 3 for x, y in zip(labels[i], labels[j])),
                             [0, 0, 1, 1, 2, 2])
            for x, y in combinations(range(6), 2):
                phase_x = (int(labels[i][x]) - int(labels[j][x])) % 3
                phase_y = (int(labels[i][y]) - int(labels[j][y])) % 3
                defect = abs((exp(2j * pi * phase_x / 3) + exp(2j * pi * phase_y / 3)) / 2)
                self.assertGreaterEqual(defect + 1e-12, 1 / 2)
        self.assertAlmostEqual(abs(1 + exp(2j * pi * 3 / 6)), 0)

    def test_fair_basis_sampling_under_the_model(self):
        gap = (sqrt(3 / 9) - sqrt(2 / 9)) / 2
        margin = sqrt(log(20) / (2 * 2500))
        self.assertLess(margin, 0.025)
        self.assertGreater(gap, 2 * margin)
