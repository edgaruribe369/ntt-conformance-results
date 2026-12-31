# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact checks for trine-plane phase repair and uniform noise certificates."""

from fractions import Fraction as F
from itertools import product
import unittest


def gaussian_product(left, right):
    a, b = left
    c, d = right
    return (a * c - b * d, a * d + b * c)


def projection(vector, squared_norm):
    return tuple(
        tuple(tuple(entry / squared_norm for entry in
                    gaussian_product(left, (right[0], -right[1])))
              for right in vector)
        for left in vector
    )


def linear_combination(*terms):
    return tuple(
        tuple(tuple(sum(weight * matrix[i][j][component] for weight, matrix in terms)
                    for component in range(2))
              for j in range(4))
        for i in range(4)
    )


def diagonal(entries):
    return tuple(
        tuple((F(entries[i]) if i == j else F(0), F(0)) for j in range(4))
        for i in range(4)
    )


def phase(tangent):
    """The phase exp(i δ) for tangent = tan(δ/2)."""
    t = tangent
    return ((1 - t * t) / (1 + t * t), 2 * t / (1 + t * t))


def construction(tangent):
    """Return the adjusted reference edge, two target rays, and leakage ratio."""
    t = tangent
    edge = projection(((1, t), (-1, t), (0, -2 * t), (0, 0)),
                      2 * (1 + 3 * t * t))
    a, b = phase(-t)
    targets = tuple(projection(((1, 0), (-sign * a, -sign * b), (0, 0), (0, 0)), F(2))
                    for sign in (1, -1))
    s = 2 * t * t / (1 + t * t)
    return edge, targets, s


def conditional_sign_twirl(matrix, edge_sign):
    compatible = [(1, x, y, z) for x, y, z in product((1, -1), repeat=3)
                  if x == edge_sign]
    return tuple(
        tuple(tuple(entry * F(sum(signs[i] * signs[j] for signs in compatible),
                              len(compatible)) for entry in matrix[i][j])
              for j in range(4))
        for i in range(4)
    )


class PhaseRobustChecks(unittest.TestCase):
    def test_rank_two_phase_repair_and_conditional_twirl(self):
        for tangent in (F(0), F(1, 20), -F(1, 20), F(29999, 999700)):
            with self.subTest(tangent=tangent):
                edge, targets, s = construction(tangent)
                self.assertEqual(sum(edge[i][i][0] for i in range(4)), 1)
                # A vector whose first three coordinates sum to zero lies on
                # the reference trine plane. This checks every matrix column.
                for j in range(4):
                    self.assertEqual(tuple(sum(edge[i][j][part] for i in range(3))
                                           for part in (0, 1)), (0, 0))
                    self.assertEqual(edge[3][j], (0, 0))
                spectator = diagonal((0, 0, 1, 0))
                for sign, target in zip((1, -1), targets):
                    self.assertEqual(
                        conditional_sign_twirl(edge, sign),
                        linear_combination((1 / (1 + s), target),
                                           (s / (1 + s), spectator)),
                    )

    def test_diagonal_white_noise_completion(self):
        eta = F(5, 12)
        eye = diagonal((1, 1, 1, 1))
        spectator = diagonal((0, 0, 1, 0))
        for tangent in (F(1, 20), F(1, 30), F(29999, 999700)):
            edge, targets, s = construction(tangent)
            nu = 4 * s / (1 + 4 * s)
            mix = (1 - nu) * (1 + s)
            corrections = []
            for sign, target in zip((1, -1), targets):
                approximate = conditional_sign_twirl(edge, sign)
                residual = linear_combination((eta * nu / 4, eye),
                                              (-eta * (1 - nu) * s, spectator))
                measured = linear_combination((mix * eta, approximate), (1, residual))
                ideal = linear_combination((eta * (1 - nu), target), (eta * nu / 4, eye))
                self.assertEqual(measured, ideal)
                corrections.append(residual)
            # The two other labels only require uniform residuals because
            # their pre-thinned simulator rays already have the right phase.
            corrections.extend([linear_combination((eta * nu / 4, eye))] * 2)
            for residual in corrections:
                self.assertTrue(all(residual[i][i][0] >= 0 for i in range(4)))
                self.assertTrue(all(residual[i][j] == (0, 0)
                                    for i, j in product(range(4), repeat=2) if i != j))
            totals = tuple(sum(residual[i][i][0] for residual in corrections)
                           for i in range(4))
            self.assertTrue(all(0 <= total <= 1 - mix for total in totals))

    def test_helstrom_matrix_certificate(self):
        # The determinant identity holds for any h and τ in this range.
        for h, tau in product((F(9, 10), F(933, 1000)), (F(1, 40), F(2, 30003))):
            d = (1 - tau) / (h - tau)
            k = (1 - tau) / tau
            a, b = d * h - 1, d * (1 - h) + k
            self.assertGreater(a, 0)
            self.assertGreater(b, 0)
            self.assertEqual(a * b - d**2 * h * (1 - h), 0)
            self.assertEqual(k / (1 + k), 1 - tau)

    def test_concrete_phase_and_rational_error_enclosures(self):
        # δ = 6 atan(1/100), so cos(δ/3) is rational.
        angle_tangent = F(1, 100)
        p = phase(angle_tangent)
        tangent = (3 * angle_tangent - angle_tangent**3) / (1 - 3 * angle_tangent**2)
        self.assertEqual(gaussian_product(gaussian_product(p, p), p), phase(tangent))
        self.assertEqual(tangent, F(29999, 999700))
        cos_third = p[0]
        self.assertEqual(4 * cos_third**3 - 3 * cos_third, phase(tangent)[0])
        smallest_gram_eigenvalue = 1 - cos_third
        tau = smallest_gram_eigenvalue / 3
        self.assertEqual(tau, F(2, 30003))

        sqrt3_lo, sqrt3_hi = F(1732050807, 10**9), F(1732050808, 10**9)
        self.assertLess(sqrt3_lo**2, 3)
        self.assertGreater(sqrt3_hi**2, 3)
        h_lo, h_hi = tuple((1 + root / 2) / 2 for root in (sqrt3_lo, sqrt3_hi))
        eta = F(5, 12)
        lower_lo, lower_hi = tuple(tau * (eta - (1 - tau) / (3 * (h - tau)))
                                   for h in (h_lo, h_hi))
        self.assertGreater(lower_lo, F(3959, 10**9))
        self.assertLess(lower_hi, F(3960, 10**9))
        self.assertGreater(4 * lower_lo / (3 * eta), F(1267, 10**8))
        s = 2 * tangent**2 / (1 + tangent**2)
        self.assertLess(2 * eta * s / (1 + s), F(1497, 10**6))
        self.assertLess(4 * s / (1 + 4 * s), F(7146, 10**6))


    def test_published_worked_example(self):
        eta = F(5, 12)
        g = phase(F(1, 30))
        self.assertEqual(g, (F(899, 901), F(60, 901)))
        gap = 1 - g[0]
        tau = gap / 3
        # h > 37/40, since sqrt(3)/2 > 17/20.
        self.assertLess(F(17, 20)**2, F(3, 4))
        self.assertLess(F(9, 10) + tau / 10, F(37, 40))
        lower_error = tau * (eta - F(10, 27))
        self.assertEqual(lower_error, F(5, 145962))
        self.assertEqual(2 * eta * gap / (1 + gap), F(5, 2709))
        self.assertEqual(4 * lower_error / (3 * eta), F(8, 72981))
        self.assertEqual(4 * gap / (1 + 4 * gap), F(8, 909))


if __name__ == "__main__":
    unittest.main(verbosity=2)
