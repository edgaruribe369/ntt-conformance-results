"""Deterministic Jacobi phase integrals for complex codimension one and two."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import cos, exp, fsum, pi, sin, sqrt
import unittest

from check_real_pencil_tail import integrate, phase_integrals


def pencil_values(z):
    """Return L and the cosine- and sine-weighted reciprocal phase means."""
    gap = sqrt((1 - z) * (1 + z))
    lambda_plus = (1 + gap) / 2
    lambda_minus = z**2 / (2 * (1 + gap))
    if gap == 0.0:
        return sqrt(2), 1 / sqrt(2), 1 / sqrt(2)
    l_normal, e_normal = phase_integrals(sqrt(lambda_minus / lambda_plus))
    l_value = l_normal / sqrt(lambda_plus)
    q_value = e_normal * sqrt(lambda_plus)
    first = (q_value - lambda_minus * l_value) / gap
    second = (lambda_plus * l_value - q_value) / gap
    return l_value, first, second


def quartic_expectations(panels):
    def codimension_one(s):
        z = exp(-s)
        l_value, _, _ = pencil_values(z)
        return z * l_value**4

    def codimension_two(s):
        z = exp(-s)
        _, first, second = pencil_values(z)
        return z * fsum(first**j * second**(4 - j) for j in range(5)) / 5

    return integrate(codimension_one, 44, panels), integrate(codimension_two, 44, panels)


class ComplexPencilTailTests(unittest.TestCase):
    def test_weighted_means_against_phase_integrals(self):
        for z in (0.23, 0.52, 0.91, 1.0):
            gap = sqrt(1 - z**2)
            plus, minus = (1 + gap) / 2, (1 - gap) / 2

            def inverse_radius(angle):
                return 1 / sqrt(plus * cos(angle)**2 + minus * sin(angle)**2)

            l_value, j_plus, j_minus = pencil_values(z)
            l_reference = (2 / pi) * integrate(inverse_radius, pi / 2, 4096)
            plus_reference = (2 / pi) * integrate(
                lambda angle: cos(angle)**2 * inverse_radius(angle), pi / 2, 4096)
            minus_reference = (2 / pi) * integrate(
                lambda angle: sin(angle)**2 * inverse_radius(angle), pi / 2, 4096)
            self.assertAlmostEqual(l_value, l_reference, places=12)
            self.assertAlmostEqual(j_plus, plus_reference, places=12)
            self.assertAlmostEqual(j_minus, minus_reference, places=12)

    def test_uniform_mark_quartic(self):
        for z in (0.0002, 0.2, 0.8, 1.0):
            _, first, second = pencil_values(z)
            numeric = integrate(lambda u: (first * u + second * (1 - u))**4, 1, 4096)
            closed = fsum(first**j * second**(4 - j) for j in range(5)) / 5
            self.assertAlmostEqual(numeric, closed, delta=1e-10)

    def test_quadrature_refinement(self):
        for coarse, fine in zip(quartic_expectations(8192), quartic_expectations(16384)):
            self.assertAlmostEqual(coarse, fine, delta=1e-8)


if __name__ == "__main__":
    unittest.main()
