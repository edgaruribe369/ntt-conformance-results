"""Deterministic validation of real spherical Schur conditioning."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import asinh, cos, exp, fsum, lgamma, log, pi, sin, sinh, sqrt
import unittest


def log_beta(a, b):
    return lgamma(a) + lgamma(b) - lgamma(a + b)


def beta(a, b):
    return exp(log_beta(a, b))


def simpson(function, lower, upper, panels):
    step = (upper - lower) / panels
    return step / 3 * fsum(
        (1 if i in (0, panels) else 2 if i % 2 == 0 else 4) * function(lower + step * i)
        for i in range(panels + 1)
    )


def elliptic_root_pair(s):
    arithmetic, geometric = 1.0, s
    correction, weight = (1.0 - s * s) / 2, 1.0
    while arithmetic - geometric > 1e-15 * arithmetic:
        correction += weight * ((arithmetic - geometric) / 2) ** 2
        arithmetic, geometric = (arithmetic + geometric) / 2, sqrt(arithmetic * geometric)
        weight *= 2
    return 1 / arithmetic, (1 - correction) / arithmetic


def weights(n, p, common, moving):
    mark_scale = 2 * exp(
        lgamma(n / 2) - lgamma((n + 1) / 2)
        + lgamma(p / 2) - lgamma((p - 1) / 2)
    )
    return mark_scale * (common + moving / 2), mark_scale * (n - 2) * moving / (2 * (p - 1))


def log_selberg_two(a, b):
    return (
        lgamma(a) + lgamma(b) + lgamma(a + 0.5) + lgamma(b + 0.5)
        - lgamma(a + b + 0.5) - lgamma(a + b + 1) - lgamma(1.5)
    )


def radial_integral(power, squared_shape, b, panels=512):
    if squared_shape == 0:
        return beta(power + 1, b)
    if b == 0.5 and squared_shape > 0.25:
        scale = sqrt((1 - squared_shape) / squared_shape)
        limit = asinh(1 / scale)

        def flattened(q):
            radial = scale * sinh(limit * (1 - q * q))
            return q * max(0.0, 1.0 - radial * radial)**power

        return 4 * limit / sqrt(squared_shape) * simpson(flattened, 0, 1, panels)
    def integrand(theta):
        sine, cosine = sin(theta), cos(theta)
        y = sine**2
        return (2 * sine**(2 * power + 1) * cosine**(2 * b - 1)
                * (1 - squared_shape * y)**(b - 1))
    return simpson(integrand, 0, pi / 2, panels)


def endpoint_density(n, p):
    if p == n - 2:
        return p - 1
    b = (n - p - 2) / 2
    return 4 * exp(log_beta(p, b) - log_selberg_two((p - 1) / 2, b))


def shape_density(s, n, p):
    if p == n - 2:
        return (p - 1) * s**(p - 2)
    if s == 1:
        return 0
    a, b = (p - 1) / 2, (n - p - 2) / 2
    return (4 * exp(-log_selberg_two(a, b)) * s**(p - 2) * (1 - s * s)
            * radial_integral(p - 1, s * s, b))


def estimator(s, n, p, common, moving):
    all_k, all_e = elliptic_root_pair(s)
    a, b = weights(n, p, common, moving)
    if p == n - 2:
        return a * all_k + b * all_e
    upper = (n - p - 2) / 2
    scale = radial_integral(p - 1, s * s, upper)
    return (
        a * all_k * radial_integral(p - 1.5, s * s, upper) / scale
        + b * all_e * radial_integral(p - 0.5, s * s, upper) / scale
    )


def large_n_angular(w):
    def integrand(theta, power):
        return (1 + w * cos(2 * theta))**power
    return [
        simpson(lambda theta: integrand(theta, power), 0, pi, 64) / pi
        for power in (-0.5, 0.5)
    ]


def imbalance_radial_means(N, p, u):
    """Integrate around the concentrated radial beta mean."""
    w2 = u / N
    b2 = N - p - 2
    mean = p / (p + b2)
    sigma = sqrt(mean * (1 - mean) / (p + b2 + 1))
    beta_prefactor = log_beta(p, b2)

    def density(v, exponent=0):
        h = mean + v * sigma
        if h <= 0 or h >= 1:
            return 0.0
        k = 1 - w2 * (h / (1 - h))**2
        if k <= 0:
            return 0.0
        return sigma * exp(
            (p - 1 + exponent) * log(h) + (b2 - 1) * log(1 - h)
            - beta_prefactor + (b2 - 1) / 2 * log(k)
        )

    mass = simpson(density, -14, 14, 800)
    return mass, [
        simpson(lambda v: density(v, e), -14, 14, 800) / mass
        for e in (-0.5, 0.5)
    ]


def centered_shape_value(N, p, u, c1, c2):
    r_minus, r_plus = imbalance_radial_means(N, p, u)[1]
    angle_minus, angle_plus = large_n_angular(sqrt(u / N))
    a, b = weights(N + 1, p, c1, c2)
    mu = 2 * (N - 1) * (c1 + c2) / N
    return N * (a * r_minus * angle_minus + b * r_plus * angle_plus - mu)


class RealSphereSchurTests(unittest.TestCase):
    def test_finite_shape_mass_and_marked_mean(self):
        n, p = 8, 3
        self.assertAlmostEqual(simpson(lambda s: shape_density(s, n, p), 0, 1, 192), 1, places=7)
        c1, c2 = 0.5, 1.25
        def integrand(s):
            return 0 if s == 0 or s == 1 else shape_density(s, n, p) * estimator(s, n, p, c1, c2)
        mean = simpson(integrand, 0, 1, 600)
        self.assertAlmostEqual(mean, 2 * (n - 2) * (c1 + c2) / (n - 1), delta=3e-6)

    def test_nine_dimensional_modeled_variances(self):
        n = 9
        for p, benchmark in ((3, 0.2609439), (5, 0.0845742)):
            b = (n - p - 2) / 2
            a_scale, b_scale = weights(n, p, 1, 1)
            normalization = 4 * exp(-log_selberg_two((p - 1) / 2, b))

            def moment_integrand(z, power):
                if z == 0 or z == 1:
                    return 0.0
                s = z**4
                t = s * s
                k, e = elliptic_root_pair(s)

                def polynomial_radial(exponent):
                    if b == 1:
                        return 1 / (p + exponent)
                    return (1 / (p + exponent) - (1 + t) / (p + exponent + 1)
                            + t / (p + exponent + 2))

                radial_divisor = polynomial_radial(0)
                density = normalization * s**(p - 2) * (1 - t) * radial_divisor
                value = (a_scale * k * polynomial_radial(-0.5)
                         + b_scale * e * polynomial_radial(0.5)) / radial_divisor
                return 4 * z**3 * density * value**power

            mean = simpson(lambda z: moment_integrand(z, 1), 0, 1, 600)
            second = simpson(lambda z: moment_integrand(z, 2), 0, 1, 600)
            self.assertAlmostEqual(mean, 3.5, places=6)
            self.assertAlmostEqual(second - mean**2, benchmark, places=6)

    def test_tail_scaling_finite_and_corank_one(self):
        c1, c2 = 0.75, 1.75
        for n, p in ((8, 3), (8, 5), (8, 6)):
            a, b = weights(n, p, c1, c2)
            upper = (n - p - 2) / 2
            if upper:
                a *= beta(p - 0.5, upper) / beta(p, upper)
                b *= beta(p + 0.5, upper) / beta(p, upper)
            ell, height = 2 * a / pi, 2 * b / pi
            prefactor = endpoint_density(n, p) / (p - 1) * 4**(p - 1) * exp((p - 1) * height / ell)
            s = 1 / 16384
            mass = simpson(lambda u: shape_density(u, n, p), 0, s, 24)
            scaled = mass * exp((p - 1) * estimator(s, n, p, c1, c2) / ell)
            self.assertAlmostEqual(scaled / prefactor, 1, delta=2e-5)

    def test_full_sphere_exact_mean(self):
        for n in (5, 8, 14):
            c1, c2 = 1.25, 0.5
            a, b = weights(n, n - 1, c1, c2)
            self.assertAlmostEqual(a + b, 2 * (n - 2) * (c1 + c2) / (n - 1))

    def test_centered_aspect_limit(self):
        c1, c2, frac = 0.8, 1.3, 0.6
        rate = frac / (2 * (1 - frac))
        coefficient = frac * c1 / (1 - frac) + (3 * c1 + c2) / 8
        for u in (0.25, 1.0, 3.0):
            predicted = coefficient * (u - 1 / rate)
            first = centered_shape_value(250, 150, u, c1, c2)
            second = centered_shape_value(1000, 600, u, c1, c2)
            self.assertLess(abs(second - predicted), abs(first - predicted))
            self.assertAlmostEqual(second, predicted, delta=0.035)

    def test_aspect_shape_density_limit(self):
        N, p = 1000, 600
        frac = p / N
        rate = frac / (2 * (1 - frac))
        for u in (0.1, 1.0, 3.0):
            tilt_mass, _ = imbalance_radial_means(N, p, u)
            normalized_shape_kernel = (1 - u / N)**((p - 3) / 2) * tilt_mass
            self.assertAlmostEqual(normalized_shape_kernel, exp(-rate * u), delta=0.004)


if __name__ == "__main__":
    unittest.main()
