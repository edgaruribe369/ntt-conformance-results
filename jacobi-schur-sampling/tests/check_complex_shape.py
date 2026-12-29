"""Independent deterministic checks of the complex Schur phase estimator."""

# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import cos, exp, fsum, gamma, log, pi, sqrt
import unittest


def beta_moment(shape, total, power):
    return gamma(shape + power) * gamma(total) / (gamma(shape) * gamma(total + power))


def simpson(function, lo, hi, panels):
    width = (hi - lo) / panels
    return width / 3 * (
        function(lo) + function(hi) + fsum(
            (4 if j % 2 else 2) * function(lo + j * width)
            for j in range(1, panels)
        )
    )


def elliptic_from_complement(complement):
    """Complete K and E by the arithmetic-geometric mean."""
    a, b = 1.0, complement
    correction, weight = (1 - complement**2) / 2, 1.0
    while a - b > 8e-16 * a:
        half_difference = (a - b) / 2
        correction += weight * half_difference**2
        a, b = (a + b) / 2, sqrt(a * b)
        weight *= 2
    first = pi / (2 * a)
    return first, first * (1 - correction)


def overlap_moments(determinant):
    complement = determinant / (1 + sqrt(1 - determinant**2))
    first, second = elliptic_from_complement(complement)
    root = sqrt(1 + complement**2)
    return 2 * first * root / pi, 2 * second / (pi * root)


def integrate_uniform_shape(function, panels):
    # z=exp(-u) removes the integrable logarithmic endpoint.
    return simpson(lambda u: exp(-u) * function(*overlap_moments(exp(-u))), 0, 45, panels)


def sample_coefficient(dimension):
    return beta_moment(2, dimension, .5) * beta_moment(2, dimension - 1, -.5)


class ComplexShapeChecks(unittest.TestCase):
    def test_pivot_and_radial_coefficients(self):
        for dimension in range(3, 12):
            plus, minus = (beta_moment(2, dimension, power) for power in (.5, -.5))
            radius_plus, radius_minus = (
                beta_moment(2, dimension - 1, power) for power in (.5, -.5)
            )
            complement = (minus - plus) / (dimension - 2)
            self.assertAlmostEqual(complement / plus, 2 / 3)
            self.assertAlmostEqual((minus - complement) * radius_plus / (plus * radius_minus), 1)
        self.assertAlmostEqual(sample_coefficient(3), 4 / 5)
        self.assertAlmostEqual(sample_coefficient(4), 32 / 35)

    def test_shape_elliptic_against_direct_phase(self):
        for z in (1, .8, .27, .071, .017):
            large_eigenvalue = (1 + sqrt(1 - z**2)) / 2
            small_eigenvalue = (z**2 / 4) / large_eigenvalue
            def overlap(phi):
                squared_cosine = cos(phi)**2
                return large_eigenvalue * squared_cosine + small_eigenvalue * (1-squared_cosine)
            actual = overlap_moments(z)
            expected = tuple(
                2 / pi * simpson(lambda phi: overlap(phi)**power, 0, pi / 2, 8192)
                for power in (-.5, .5)
            )
            for a, b in zip(actual, expected):
                self.assertAlmostEqual(a, b, places=10)

    def test_mean_variance_and_reduction(self):
        ej, eq, ejj, ejq, eqq = (
            integrate_uniform_shape(f, 8192) for f in (
                lambda j, q: j, lambda j, q: q, lambda j, q: j*j,
                lambda j, q: j*q, lambda j, q: q*q,
            )
        )
        self.assertAlmostEqual(ej, 2, places=9)
        self.assertAlmostEqual(eq, 2/3, places=10)
        g = gamma(.25)**4 / (4 * pi**2)
        self.assertAlmostEqual(ejj, g, places=9)
        self.assertAlmostEqual(ejq, g/4 + 1/g, places=10)
        self.assertAlmostEqual(eqq, g/16 + 3/(4*g), places=10)
        variance_conditioned = (4/3)**2 * ejj + 2*(4/3)*(4/5)*ejq + (4/5)**2*eqq - (16/5)**2
        variance_phase_only = 2*ejj+2*ejq+(2/3)*eqq-(16/5)**2
        self.assertGreater(variance_conditioned, 0)
        self.assertGreater(variance_phase_only, variance_conditioned)
        exact_conditioned = 529*g/225 + 196/(75*g) - (16/5)**2
        exact_phase_only = 61*g/24 + 5/(2*g) - (16/5)**2
        self.assertAlmostEqual(variance_conditioned, exact_conditioned, places=9)
        self.assertAlmostEqual(variance_phase_only, exact_phase_only, places=9)
        self.assertAlmostEqual(
            integrate_uniform_shape(lambda j, q: ((4/3)*j+(4/5)*q)**2, 4096) - (16/5)**2,
            variance_conditioned, places=7,
        )

    def test_exact_quantile_and_exponential_prefactor(self):
        j, q = overlap_moments(1)
        previous = (4/3)*j + (4/5)*q
        for z in (.9, .6, .1, .01, .001, 1e-5, 1e-7):
            j, q = overlap_moments(z)
            quantile = (4/3)*j + (4/5)*q
            self.assertGreater(quantile, previous)
            previous = quantile
        self.assertAlmostEqual(log(z) + (3*pi/8)*quantile, log(8) + 3/5, places=10)


if __name__ == "__main__":
    unittest.main()
