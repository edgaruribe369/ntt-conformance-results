"""Deterministic checks of the tuned rank-three residual shape."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from math import exp, expm1, factorial, fsum, lgamma, log1p, pi, sqrt
from unittest import TestCase, main


def angular_power_changes(shape, exponent, terms=12):
    """Series of E[(1 + d·U)^exponent] - 1, for U Dirichlet(1/2,1/2,1/2)."""
    half_ratio = [1.0]
    for k in range(1, terms + 1):
        half_ratio.append(half_ratio[-1] * (k - 0.5) / k)
    series = [0.0] * (terms + 1)
    binomial = 1.0
    rising = 1.0
    for degree in range(1, terms + 1):
        binomial *= (exponent + 1 - degree) / degree
        rising *= degree + 0.5
        monomials = []
        for first in range(degree + 1):
            for second in range(degree - first + 1):
                third = degree - first - second
                monomials.append(
                    half_ratio[first] * half_ratio[second] * half_ratio[third]
                    * shape[0]**first * shape[1]**second * shape[2]**third
                )
        series[degree] = binomial * factorial(degree) * fsum(monomials) / rising
    return fsum(series)


def conditional_shift(ambient, direction, c1=0.0, c2=1.0):
    """Z(shape)-Z(0) by centered beta quadrature, p=m/11 and residual rank 3."""
    moving = ambient // 11
    deficit = ambient - moving
    p = moving
    n = ambient
    shape = tuple(value / sqrt(n) for value in direction)
    a = 1.5 * p
    b = 1.5 * (deficit - 4) + 1
    r0 = a / (a + b)
    sd = sqrt(b / (a * (a + b + 1)))
    upper_power = (deficit - 4) / 2
    root = exp(lgamma(2.5) - lgamma(2)
               + lgamma((n + 1) / 2) - lgamma((n + 2) / 2))
    inverse_mass = exp(lgamma(1) - lgamma(1.5)
                       + lgamma(p / 2) - lgamma((p - 1) / 2))
    first_coefficient = root * (c1 + c2 / 3) * inverse_mass / sqrt(r0)
    second_coefficient = (root * (n - 1) * c2 / 3
                          * inverse_mass * 2 / (p - 1) * sqrt(r0))

    def tilt(r):
        ratio = r / (1 - r)
        return upper_power * fsum(log1p(-ratio * d) for d in shape)

    tilt0 = tilt(r0)

    def integrals(z):
        delta = sd * z
        quadratic = (a - 1) * log1p(delta) + (b - 1) * log1p(-r0 * delta / (1 - r0))
        density = exp(quadratic)
        centered_tilt = expm1(tilt(r0 * (1 + delta)) - tilt0)
        inv = 1 / sqrt(1 + delta)
        root_x = sqrt(1 + delta)
        return (density, density * centered_tilt,
                density * (inv - 1), density * (root_x - 1),
                density * centered_tilt * (inv - 1),
                density * centered_tilt * (root_x - 1))

    # Composite Simpson, evaluating the six integrands at shared nodes.
    lo, hi, panels = -15.0, 16.0, 3100
    step = (hi - lo) / panels
    rows = []
    for index in range(panels + 1):
        weight = 1 if index in (0, panels) else 4 if index % 2 else 2
        rows.append(tuple(weight * term for term in integrals(lo + step * index)))
    normalizer, tilt_mass, inv, root_x, tilt_inv, tilt_root = map(fsum, zip(*rows))
    ew = 1 + tilt_mass / normalizer
    einv = 1 + inv / normalizer
    eroot = 1 + root_x / normalizer
    shift_inv = (tilt_inv / normalizer - (tilt_mass / normalizer) * (einv - 1)) / ew
    shift_root = (tilt_root / normalizer - (tilt_mass / normalizer) * (eroot - 1)) / ew
    angular_inverse = angular_power_changes(shape, -0.5)
    angular_root = angular_power_changes(shape, 0.5)
    return (first_coefficient * (shift_inv + angular_inverse * (einv + shift_inv))
            + second_coefficient * (shift_root + angular_root * (eroot + shift_root)))


def cubic_even_moment(power):
    # R^2 = 2 chi-square_5; E R^(3*power) = 4^(3*power/2) (5/2)_(3*power/2)
    order = 3 * power // 2
    moment = Fraction(4**order, 6**(power // 2) * (power + 1))
    for j in range(order):
        moment *= Fraction(5, 2) + j
    return moment


class RankThreeCubicChecks(TestCase):
    def test_trace_angle_and_uniform_coordinate(self):
        from math import cos, sin
        for angle in (0.08, 0.24, 0.47, 0.79):
            eigenvalues = [sqrt(2 / 3) * cos(angle + 2 * pi * i / 3)
                           for i in range(3)]
            self.assertAlmostEqual(sum(eigenvalues), 0, places=14)
            self.assertAlmostEqual(sum(x*x for x in eigenvalues), 1, places=14)
            self.assertAlmostEqual(sum(x**3 for x in eigenvalues),
                                   cos(3*angle) / sqrt(6), places=14)
            vandermonde = abs((eigenvalues[0] - eigenvalues[1])
                             * (eigenvalues[0] - eigenvalues[2])
                             * (eigenvalues[1] - eigenvalues[2]))
            self.assertAlmostEqual(vandermonde, sin(3*angle) / sqrt(2), places=14)

    def test_exact_moments_and_benchmark(self):
        self.assertEqual(cubic_even_moment(2), 140)
        self.assertEqual(cubic_even_moment(4), 240240)
        self.assertEqual(cubic_even_moment(4) / cubic_even_moment(2)**2,
                         Fraction(429, 35))
        cubic = -Fraction(1, 1200) - Fraction(1, 140)
        self.assertEqual(cubic, -Fraction(67, 8400))
        self.assertEqual(cubic**2 * 10**3 * cubic_even_moment(2),
                         Fraction(4489, 504))

    def test_tuned_cubic_against_direct_beta_integration(self):
        direction = (2.0, -0.5, -1.5)
        limit = -67 / 8400 * sum(x**3 for x in direction)
        for ambient, tolerance in ((11000, 0.001), (44000, 0.0004), (176000, 0.0001)):
            shift = conditional_shift(ambient, direction)
            opposite = conditional_shift(ambient, tuple(-x for x in direction))
            cubic = ambient**1.5 * (shift - opposite) / 2
            self.assertAlmostEqual(cubic, limit, delta=tolerance)
            # The average cancels the cubic and the tuned quadratic vanishes.
            even = ambient * (shift + opposite) / 2
            self.assertAlmostEqual(even, 0, delta=tolerance)

    def test_exact_finite_rank_three_calibration(self):
        moving = 1000
        ambient = 11 * moving
        alpha = Fraction(3 * moving, 2)
        eta = 15 * moving - 5
        ratio = (
            Fraction(ambient - 1, moving - 1)
            * (alpha - Fraction(1, 2)) / (alpha + eta - Fraction(1, 2))
            * (Fraction(1, 5) + (2 * alpha + Fraction(3, 2)) / (eta - 2))
            / (Fraction(3, 5) + (2 * alpha + Fraction(1, 2)) / (eta - 2))
        )
        common_weight = Fraction(1629 * moving - 409,
                                 33 * (moving - 1) * (120 * moving - 37))
        self.assertEqual(ratio, (3 * common_weight + 1) / 2)
        self.assertGreater(common_weight, 0)
        direction = (0.02, -0.005, -0.015)
        opposite = tuple(-value for value in direction)
        pure = conditional_shift(ambient, direction) + conditional_shift(ambient, opposite)
        tuned = (
            conditional_shift(ambient, direction, c1=float(common_weight))
            + conditional_shift(ambient, opposite, c1=float(common_weight))
        )
        self.assertLess(abs(tuned), abs(pure) / 100)

    def test_quadratic_response_to_common_axis_mark(self):
        direction = (2.0, -0.5, -1.5)
        ambient = 44000
        test = conditional_shift(ambient, direction, c1=1.0, c2=0.0)
        opposite = conditional_shift(ambient, tuple(-x for x in direction),
                                     c1=1.0, c2=0.0)
        angular_coefficient = 3 * (3 / 2) / (4 * 3 * 5)
        radial_coefficient = (3 / 2) / (2 * 3 * 10)
        coefficient = angular_coefficient + radial_coefficient
        self.assertAlmostEqual(ambient * (test + opposite) / 2,
                               coefficient * sum(x*x for x in direction),
                               delta=0.002)


if __name__ == "__main__":
    main()
