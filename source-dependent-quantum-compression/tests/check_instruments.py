"""Independent checks for finite-label compression of nonuniform sources."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from cmath import exp
from fractions import Fraction as F
from itertools import product
from math import pi, sqrt
from unittest import TestCase, main


def fidelity_of_diagonal_kraus(source, kraus):
    """Evaluate the squared entanglement fidelity of diagonal Kraus operators."""
    return sum(sum(p * x for p, x in zip(source, branch)) ** 2 for branch in kraus)


class SourceSpectrumChecks(TestCase):
    def test_two_label_exact_nonuniform_parent(self):
        source = (F(9, 23), F(8, 23), F(6, 23))
        kraus = ((F(4, 5), 1, 0), (F(3, 5), 0, 1))
        self.assertTrue(all(sum(x ** 2 for x in entries) == 1 for entries in zip(*kraus)))
        self.assertEqual(fidelity_of_diagonal_kraus(source, kraus), F(361, 529))
        self.assertEqual(source[1] ** 2 + source[2] ** 2, F(100, 529))
        self.assertEqual(2 * sum(p ** 2 for p in source), F(362, 529))

    def test_three_label_saturation_cptp_parent(self):
        source = (F(9, 23), F(8, 23), F(6, 23))
        spectrum = (F(162, 181), F(128, 181), F(72, 181))
        self.assertEqual(sum(spectrum), 2)
        self.assertTrue(all(0 <= x <= 1 for x in spectrum))
        deficit = tuple(1 - x for x in spectrum)
        self.assertEqual(sum(deficit), 1)
        omega = exp(2j * pi / 3)
        unit_vectors = [tuple(sqrt(d) * omega ** (s * j) for j, d in enumerate(deficit))
                        for s in range(3)]
        total_projection = [[0j] * 3 for _ in range(3)]
        fidelity = 0.0
        for vector in unit_vectors:
            projection = [[(i == j) - vector[i] * vector[j].conjugate() for j in range(3)]
                          for i in range(3)]
            for i, j in product(range(3), repeat=2):
                total_projection[i][j] += projection[i][j] / 3
                squared = sum(projection[i][k] * projection[k][j] for k in range(3))
                self.assertAlmostEqual(abs(squared - projection[i][j]), 0)
            trace = sum(p * projection[i][i] / sqrt(3 * spectrum[i])
                        for i, p in enumerate(source))
            fidelity += abs(trace) ** 2
        for i, j in product(range(3), repeat=2):
            expected = spectrum[i] if i == j else 0
            self.assertAlmostEqual(abs(total_projection[i][j] - expected), 0)
            # The induced Kraus operators are P_s T^{-1/2}/sqrt(3).
            completeness = total_projection[i][j] / sqrt(spectrum[i] * spectrum[j])
            self.assertAlmostEqual(abs(completeness - (i == j)), 0)
        self.assertAlmostEqual(fidelity, F(362, 529))

    def test_principal_pair_optima_are_ordered_and_rational(self):
        for dimension in range(2, 20):
            source = tuple(F(i * i) for i in range(dimension, 0, -1))
            source = tuple(p / sum(source) for p in source)
            for width in range(1, dimension):
                intersection = max(0, 2 * width - dimension)
                pairs = min(width, dimension - width)
                pairs_weights = ((source[intersection + i],
                                  source[intersection + 2 * pairs - 1 - i])
                                 for i in range(pairs))
                last_cosine = F(1)
                spectrum_trace = F(intersection)
                for left, right in pairs_weights:
                    mass = left * left + right * right
                    cosine = (left * left - right * right) / mass
                    self.assertTrue(0 <= cosine <= last_cosine)
                    last_cosine = cosine
                    high, low, off_diagonal = left * left / mass, right * right / mass, left * right / mass
                    self.assertEqual(high + low, 1)
                    self.assertEqual(high * low, off_diagonal * off_diagonal)
                    spectrum_trace += high + low
                    self.assertAlmostEqual(left * sqrt(high) + right * sqrt(low), sqrt(mass))
                self.assertEqual(spectrum_trace, width)



    def test_unequal_pair_yields_interior_weight_optimum(self):
        # Dimensions (5; 3,2), with middle source component unpaired.
        weights = (F(12), F(10), F(8), F(6), F(1))
        pairs = ((weights[0], weights[4]), (weights[1], weights[3]))
        switches = tuple(a * a / (a * a + c * c) for a, c in pairs)
        self.assertEqual(switches, (F(144, 145), F(25, 34)))
        coefficient_high = weights[2] + weights[1]
        coefficient_low = weights[3]
        alpha = coefficient_high ** 2 / (coefficient_high ** 2 + coefficient_low ** 2)
        self.assertEqual(alpha, F(9, 10))
        self.assertLess(switches[1], alpha)
        self.assertLess(alpha, switches[0])

        def root_fidelity(weight):
            pair_score = sum(a * sqrt(max(weight, crossing))
                             + c * sqrt(1 - max(weight, crossing))
                             for (a, c), crossing in zip(pairs, switches))
            return (weights[2] * sqrt(weight) + pair_score) / sum(weights)

        exact = (sqrt(145) + sqrt(360)) / 37
        self.assertAlmostEqual(root_fidelity(alpha), exact)
        self.assertLessEqual(max(root_fidelity(F(j, 1000)) for j in range(500, 1001)),
                             exact + 1e-15)
        for crossing in switches:
            high = max(alpha, crossing)
            cosine_squared = 1 - high * (1 - high) / (alpha * (1 - alpha))
            self.assertTrue(0 <= cosine_squared <= 1)
            self.assertEqual(alpha * (1 - alpha) * (1 - cosine_squared), high * (1 - high))


if __name__ == "__main__":
    main()
