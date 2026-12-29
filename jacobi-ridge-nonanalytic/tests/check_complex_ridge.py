# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Check the first nonanalytic terms of two complex two-plane examples."""

from fractions import Fraction
from math import factorial, prod, sqrt
from unittest import TestCase

from scipy.integrate import quad


def beta_with_integral_second_argument(a, b):
    return Fraction(factorial(b - 1), 1) / prod(a + i for i in range(b))


def ordered_normalizer(a, repulsion):
    # Input endpoint exponent at one is 1 in both worked examples.
    # Substitute x=y*z and use 1-y*z in the inner integral.
    beta = beta_with_integral_second_argument
    return (
        beta(a, repulsion + 1) * beta(2 * a + repulsion, 2)
        - beta(a + 1, repulsion + 1) * beta(2 * a + repulsion + 1, 2)
    )


def constants(a):
    a = Fraction(a)
    c = 1 / ordered_normalizer(a, 2)
    h = c * beta_with_integral_second_argument(a + Fraction(5, 2), 2)
    if a == 1:
        return Fraction(0), 2 * h
    linear = c * ordered_normalizer(a - Fraction(3, 2), 4) / 2
    return linear, -Fraction(4, 3) * h


def normalized_deficit(a, ridge):
    """Divide the trace-ratio deficit, minus its preceding linear term, by the cusp."""
    normalizer = float(ordered_normalizer(Fraction(a), 2))

    def outer(y):
        cap = sqrt(y)
        cut = min(cap, sqrt(ridge))

        def inner(w):
            x = w * w
            x_plus_y = x + y
            xy = x * y
            xy_ridge = (x + ridge) * (y + ridge)
            root = sqrt(xy)
            root_ridge = sqrt(xy_ridge)
            denominator_no_root = root_ridge * (
                x_plus_y * root_ridge + (x_plus_y + 2 * ridge) * root
            )
            common = (x * y) ** (a - 1) * (1 - x) * (1 - y) * (y - x) ** 4
            if a == 1:
                # Rationalize f(0)-f(ridge) exactly, then divide by sqrt(ridge).
                return (2 * w * common * sqrt(ridge) * (x_plus_y + ridge)
                        / (root * denominator_no_root))
            # Write f(0)-f(ridge) as ridge times the endpoint derivative
            # times a ratio. Rationalize the ratio minus one before scaling.
            adjustment = -ridge * (x_plus_y + ridge) * (
                x_plus_y + (x_plus_y + 2 * ridge) * xy / (root_ridge * root + xy)
            ) / denominator_no_root
            return w * common * adjustment / (xy * root * sqrt(ridge))

        inner_value = quad(inner, 0, cut, epsabs=3e-10, epsrel=3e-9, limit=200)[0]
        if cut < cap:
            inner_value += quad(inner, cut, cap, epsabs=3e-10,
                                epsrel=3e-9, limit=200)[0]
        return inner_value

    return quad(outer, 0, 1, epsabs=3e-10, epsrel=3e-9, limit=100)[0] / normalizer


class ComplexRidgeTests(TestCase):
    def test_exact_constants(self):
        self.assertEqual(constants(1), (Fraction(0), Fraction(64, 7)))
        self.assertEqual(constants(2), (Fraction(24576, 2695), -Fraction(1280, 33)))

    def test_two_complex_fractional_terms(self):
        for a in (1, 2):
            reference = float(constants(a)[1])
            coarse = normalized_deficit(a, 1e-5)
            fine = normalized_deficit(a, 1e-8)
            self.assertLess(abs(fine - reference), abs(coarse - reference))
            self.assertAlmostEqual(fine, reference, delta=0.04)


def scaled_second_derivative(ridge):
    """Return sqrt(ridge) D''(ridge) for n=7, k=4, d=2 with D=-F'."""
    normalizer = float(ordered_normalizer(Fraction(3), 2))

    def outer(y):
        cap = sqrt(y)
        cut = min(cap, sqrt(ridge))

        def inner(w):
            x = w * w
            ax, ay = x + ridge, y + ridge
            second_derivative_factor = 15 / (4 * ax**2) + 9 / (2 * ax * ay) + 15 / (4 * ay**2)
            return (
                sqrt(ridge) * w * (x * y)**2 * (1 - x) * (1 - y) * (y - x)**4
                * second_derivative_factor / ((ax * ay)**1.5)
            )

        total = quad(inner, 0, cut, epsabs=3e-10, epsrel=3e-9, limit=200)[0]
        if cut < cap:
            total += quad(inner, cut, cap, epsabs=3e-10, epsrel=3e-9, limit=200)[0]
        return total

    return quad(outer, 0, 1, epsabs=3e-10, epsrel=3e-9, limit=100)[0] / normalizer


class HigherComplexRidgeTests(TestCase):
    def test_nonanalytic_term_after_a_quadratic_polynomial(self):
        a = Fraction(3)
        boundary = (
            beta_with_integral_second_argument(a + Fraction(5, 2), 2)
            / ordered_normalizer(a, 2)
        )
        self.assertEqual(Fraction(16, 15) * boundary, Fraction(15360, 143))
        reference = float(2 * boundary)
        coarse = scaled_second_derivative(1e-8)
        fine = scaled_second_derivative(1e-10)
        self.assertLess(abs(fine - reference), abs(coarse - reference))
        self.assertAlmostEqual(fine, reference, delta=0.03)
