"""Exact and numerical checks for growing-rank cubic Haar scores."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import comb, exp, expm1, factorial, fsum, log1p, prod, sqrt
from unittest import TestCase, main


def radial_parameters(ambient, moving, rank):
    upper = Fraction(ambient - moving - rank - 1, 2)
    return Fraction(rank * moving, 2), rank * upper + 1, upper


def finite_score_constants(ambient, moving, rank):
    """Compute curvature-calibrated coefficients in units of D_m E sqrt(T_0)."""
    alpha, eta, upper = radial_parameters(ambient, moving, rank)
    inverse_quad = Fraction(3, rank + 2) + (2 * alpha + Fraction(1, 2)) / (eta - 2)
    root_quad = Fraction(1, rank + 2) + (2 * alpha + Fraction(3, 2)) / (eta - 2)
    inverse_mass_ratio = root_quad / inverse_quad
    model_mark_ratio = (
        inverse_mass_ratio * Fraction(ambient - 1, moving - 1)
        * (alpha - Fraction(1, 2)) / (alpha + eta - Fraction(1, 2))
    )
    common_mark = ((rank - 1) * model_mark_ratio - 1) / (
        rank + (rank - 1) * model_mark_ratio - 1
    )

    def radial_cubic(exponent):
        # Normalized covariance with the cubic upper-edge tilt.
        shifted = prod(alpha + exponent + i for i in range(3))
        unshifted = prod(alpha + i for i in range(3))
        return -upper * (shifted - unshifted) / (3 * prod(eta - j for j in range(1, 4)))

    angular_denominator = 2 * rank * (rank + 2) * (rank + 4)
    cubic = inverse_mass_ratio * (radial_cubic(Fraction(-1, 2)) - Fraction(5, angular_denominator))
    cubic += radial_cubic(Fraction(1, 2)) + Fraction(1, angular_denominator)
    return common_mark, inverse_mass_ratio, cubic


def angular_shift(shape, exponent, degree=12):
    """Average the analytic spherical factor minus one by its moment series."""
    rank = len(shape)
    powers = [0.0, 0.0] + [fsum(value**j for value in shape) for j in range(2, degree + 1)]
    generating = [1.0]
    rising = 1.0
    falling = 1.0
    terms = []
    for j in range(1, degree + 1):
        generating.append(fsum(powers[i] * generating[j - i] for i in range(1, j + 1)) / (2 * j))
        rising *= rank / 2 + j - 1
        falling *= exponent - j + 1
        terms.append(falling * generating[j] / rising)
    return fsum(terms)


def log1pmx(value):
    """Evaluate log(1+x)-x without dropping its leading quadratic term."""
    if abs(value) > 0.025:
        return log1p(value) - value
    return value * value * fsum((-1) ** (j - 1) * value ** (j - 2) / j for j in range(2, 13))


def score_shift_quadrature(ambient, moving, shape):
    """Centered finite beta quadrature and spherical moment integration."""
    rank = len(shape)
    alpha, eta, upper = map(float, radial_parameters(ambient, moving, rank))
    _, inverse_weight, _ = finite_score_constants(ambient, moving, rank)
    odds = alpha / eta
    stdev = sqrt(eta / (alpha * (alpha + eta + 1)))
    slope_adjustment = odds * fsum(d*d / (1 - odds*d) for d in shape)
    ratios = [d / (1 - odds*d) for d in shape]
    panels = 600
    rows = []
    for index in range(panels + 1):
        rel = stdev * (-15 + 30 * index / panels)
        log_mass = (alpha - 1) * log1pmx(rel) + (eta - 1) * log1pmx(-odds * rel)
        log_mass += (odds - 1) * rel
        mass = exp(log_mass) * (1 if index in (0, panels) else 4 if index % 2 else 2)
        change_odds = odds * rel * (1 + odds) / (1 - odds * rel)
        log_tilt = fsum(log1pmx(-value * change_odds) for value in ratios)
        log_tilt -= slope_adjustment * change_odds
        change = expm1(upper * log_tilt)
        hs = expm1(0.5 * log1p(rel))
        hi = -hs / (1 + hs)
        rows.append((mass, mass * change, mass * hs, mass * hi, mass * change * hs, mass * change * hi))

    mass, change, hs, hi, tilted_hs, tilted_hi = map(fsum, zip(*rows))
    root0, inv0 = hs / mass, hi / mass
    root_shift = (tilted_hs - change * root0) / (mass + change) / (1 + root0)
    inv_shift = (tilted_hi - change * inv0) / (mass + change) / (1 + inv0)
    angle_root = angular_shift(shape, 0.5)
    angle_inv = angular_shift(shape, -0.5)
    return (
        float(inverse_weight) * fsum((inv_shift, angle_inv, inv_shift * angle_inv))
        + fsum((root_shift, angle_root, root_shift * angle_root))
    )


def triangle_fourth_moment_exact(rank):
    """Enumerate Gaussian edge multiplicities over all four-triangle choices."""
    triangles = [tuple(combinations(vertices, 2)) for vertices in combinations(range(rank), 3)]
    total = 0
    for chosen in combinations_with_replacement(range(len(triangles)), 4):
        edge_counts = Counter(edge for index in chosen for edge in triangles[index])
        if any(count % 2 for count in edge_counts.values()):
            continue
        multinomial = factorial(4) // prod(factorial(k) for k in Counter(chosen).values())
        total += multinomial * prod(3 if count == 4 else 1 for count in edge_counts.values())
    return total


def trace_free_cubic_variance(rank):
    """Variance from independent triangles, squares and trace-free diagonals."""
    diagonal_covariance = Fraction(-2, rank)
    diagonal_variance = 2 + diagonal_covariance
    diagonal_cubes = 6 * (
        rank * diagonal_variance**3 + rank * (rank - 1) * diagonal_covariance**3
    )
    centered_squares = (
        18 * comb(rank, 2) * (2 * diagonal_variance + 2 * diagonal_covariance)
    )
    return 36 * comb(rank, 3) + centered_squares + diagonal_cubes


class GrowingCubicChecks(TestCase):
    def test_exact_calibration_at_rank_three_threshold(self):
        common, inverse_ratio, cubic = finite_score_constants(11000, 1000, 3)
        expected = Fraction(1629 * 1000 - 409, 33 * 999 * (120000 - 37))
        self.assertEqual(common / (1 - common), expected)
        self.assertLess(inverse_ratio, 1)
        self.assertLess(cubic, 0)

    def test_exact_curvature_and_cubic_limits(self):
        for fraction in (Fraction(1, 3), Fraction(1, 2), Fraction(2, 3)):
            with self.subTest(fraction=fraction):
                rank = 1024
                ambient = 3 * rank**4
                moving = int(ambient * fraction)
                common, inverse_ratio, cubic = finite_score_constants(ambient, moving, rank)
                self.assertLess(abs(common - Fraction(1, 2)), Fraction(1, 500))
                self.assertLess(abs(rank * (inverse_ratio - 1) + (1 - fraction) / fraction),
                                Fraction(1, 50))
                self.assertLess(abs(rank**2 * cubic + fraction / (2 * (1 - fraction))),
                                Fraction(1, 50))

    def test_cubic_against_centered_beta_quadrature(self):
        rank, ambient, moving = 12, 3145728, 1572864
        shape = tuple(value / sqrt(ambient) for value in (2, -1, -1) * (rank // 3))
        _, _, coefficient = finite_score_constants(ambient, moving, rank)
        predicted = float(coefficient) * fsum(d**3 for d in shape)
        positive = score_shift_quadrature(ambient, moving, shape)
        negative = score_shift_quadrature(ambient, moving, tuple(-d for d in shape))
        self.assertLess(abs((positive - negative) / (2 * predicted) - 1), 2e-5)
        self.assertLess(abs((positive + negative) / (2 * predicted)), 0.08)

    def test_exact_triangle_fourth_moment(self):
        for rank in range(3, 7):
            n = comb(rank, 3)
            self.assertEqual(triangle_fourth_moment_exact(rank), 3*n*n + 24*n + 96*comb(rank, 4))

    def test_trace_free_gaussian_cubic_variance(self):
        for rank in range(2, 20):
            dimension = rank * (rank + 1) // 2 - 1
            expected = Fraction(12 * dimension * (rank - 2) * (rank + 4), rank)
            self.assertEqual(trace_free_cubic_variance(rank), expected)
        self.assertEqual(trace_free_cubic_variance(3), 140)


if __name__ == "__main__":
    main()
