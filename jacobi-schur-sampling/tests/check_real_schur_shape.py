"""Independently check real Schur conditioning with scalar deterministic quadrature."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import cos, exp, fsum, gamma, pi, sin, sqrt
import unittest


def beta(a, b):
    return gamma(a) * gamma(b) / gamma(a + b)


def normalized_elliptic(complement):
    """Return (2K/π,2E/π) using a complementary modulus."""
    a, b = 1.0, complement
    correction, weight = (1.0 - complement**2) / 2, 1.0
    while a - b > 1e-15 * a:
        difference = (a - b) / 2
        correction += weight * difference**2
        a, b = (a + b) / 2, sqrt(a * b)
        weight *= 2
    return 1 / a, (1 - correction) / a


def real_weights(n, common, moving):
    b = (n - 3) / 2
    m = beta(2, b) / beta(1.5, b)
    return m * (common + moving / 2), m * (n - 2) * moving / 2


def shape_edge(n, common, moving):
    scale_a, scale_b = real_weights(n, common, moving)
    beta_shape = (n - 4) / 2
    if n > 4:
        scale_a *= beta(1.5, beta_shape) / beta(2, beta_shape)
        scale_b *= beta(2.5, beta_shape) / beta(2, beta_shape)
    return 2 * scale_a / pi, 2 * scale_b / pi


def sphere_integral(func, panels=4096):
    """Integrate over a uniform complementary modulus using s=u^4."""
    total = []
    for j in range(1, panels + 1):
        u = j / panels
        weight = 1 if j == panels else 4 if j % 2 else 2
        total.append(weight * 4 * u**3 * func(u**4))
    return fsum(total) / (3 * panels)


def phase_simpson(func, panels=1024):
    step = (pi / 2) / panels
    interior = fsum(
        (4 if i % 2 else 2) * func(i * step) for i in range(1, panels)
    )
    return (2 / pi) * step / 3 * (func(0) + interior + func(pi / 2))


def weighted_kernel(s):
    L, Q = normalized_elliptic(s)
    return L - 2 * (Q - s * s * L) / (1 - s * s)


def scaled_anisotropic_survival(threshold, epsilon, panels=256):
    m = 8 / (3 * pi)
    leading = 2 * m * (1 + epsilon) / pi
    lower_scale = 2 * m * (1 - epsilon) / pi

    def integrand(phi):
        left, right = 0.0, 2 * threshold / lower_scale
        for _ in range(46):
            midpoint = (left + right) / 2
            modulus = exp(-midpoint)
            L, _ = normalized_elliptic(modulus)
            value = m * (L + epsilon * cos(2 * phi) * weighted_kernel(modulus))
            if value < threshold:
                left = midpoint
            else:
                right = midpoint
        return exp(threshold / leading - (left + right) / 2)

    return sqrt(threshold) * phase_simpson(integrand, panels)


class RealSchurShapeTests(unittest.TestCase):
    def test_beta_constants(self):
        for dim in (4, 5, 6, 9, 20):
            b = (dim - 3) / 2
            root_mean = beta(2, b) / beta(1.5, b)
            inverse_mean = beta(1, b) / beta(1.5, b)
            self.assertAlmostEqual((inverse_mean - root_mean) / (dim - 3),
                                   root_mean / 2)
            ell, height = shape_edge(dim, 0.5, 1.25)
            gamma_ratio = gamma(dim / 2) ** 2 / (
                gamma((dim - 1) / 2) * gamma((dim + 1) / 2))
            self.assertAlmostEqual(ell, 2 / pi * 1.125 * gamma_ratio)
            self.assertAlmostEqual(height / ell, 3 * (dim - 2) * 1.25 /
                                   (2 * (dim - 1) * 1.125))

    def test_shape_tail_and_prefactor_in_dimensions_four_and_six(self):
        for dim in (4, 6):
            scale_a, scale_b = real_weights(dim, 1, 1)
            if dim == 6:
                scale_a *= 4 / 3
                scale_b *= 4 / 5
            ell, height = shape_edge(dim, 1, 1)
            prefactor = 8 * (dim - 3) / (dim - 2) * exp(height / ell)
            for s in (2 ** -9, 2 ** -12, 2 ** -15):
                k, e = normalized_elliptic(s)
                value = scale_a * k + scale_b * e
                cdf = s if dim == 4 else (3 * s - s**3) / 2
                self.assertAlmostEqual(cdf * exp(value / ell) / prefactor,
                                       1.0, delta=2e-5)

    def test_real_dimension_four_mean_and_variance(self):
        A, B = real_weights(4, 1, 1)
        def moments(s):
            k, e = normalized_elliptic(s)
            return A * k + B * e
        mean = sphere_integral(moments)
        variance = sphere_integral(lambda s: moments(s) ** 2) - mean**2
        self.assertAlmostEqual(mean, 8 / 3, places=9)
        self.assertAlmostEqual(variance, 0.492125856742, places=8)
        self.assertLess(variance, 1.394405895696)

    def test_anisotropic_weighted_phase_identity(self):
        for s in (.05, .2, .5, .8):
            direct = phase_simpson(
                lambda h: cos(2 * h) / sqrt(s * s * cos(h)**2 + sin(h)**2))
            self.assertAlmostEqual(weighted_kernel(s), direct, places=11)

    def test_anisotropic_gaussian_prefactor(self):
        epsilon = .4
        m = 8 / (3 * pi)
        limit = 4 * (1 + epsilon) / pi * sqrt(m / epsilon) * exp(
            -2 * epsilon / (1 + epsilon))
        coarse = scaled_anisotropic_survival(50, epsilon)
        fine = scaled_anisotropic_survival(200, epsilon)
        self.assertLess(abs(fine - limit), abs(coarse - limit) / 3)
        self.assertAlmostEqual(fine / limit, 1, delta=.005)

    def test_large_dimension_shape_inverse(self):
        for u in (0.1, 0.25, 0.5, 0.75, 0.9999):
            s = u / (1 + sqrt(1 - u * u))
            self.assertAlmostEqual(2 * s / (1 + s * s), u)
        ell, height = shape_edge(100, 1.0, 1.0)
        self.assertAlmostEqual(ell, 3 / pi, delta=0.005)
        self.assertAlmostEqual(height, 3 / pi, delta=0.02)


if __name__ == "__main__":
    unittest.main()
