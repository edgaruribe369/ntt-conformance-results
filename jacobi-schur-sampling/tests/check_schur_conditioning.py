"""Deterministic checks for the real phase estimator after Schur conditioning."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import math
import unittest


def simpson(function, lower, upper, panels):
    if panels % 2:
        raise ValueError("Simpson quadrature needs an even number of panels")
    step = (upper - lower) / panels
    return step * math.fsum(
        (1 if index in (0, panels) else 4 if index % 2 else 2)
        * function(lower + step * index)
        for index in range(panels + 1)
    ) / 3


def beta(a, b):
    return math.exp(math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b))


def phase_integrals(complement):
    """Return 2K/π and 2E/π by the arithmetic-geometric mean."""
    x, y = 1.0, complement
    correction = (1 - complement**2) / 2
    weight = 1.0
    while x - y > 8e-16 * x:
        half_difference = (x - y) / 2
        correction += weight * half_difference**2
        x, y = (x + y) / 2, math.sqrt(x * y)
        weight *= 2
    return 1 / x, (1 - correction) / x


def n4_moment_stats(panels):
    values = []
    for powers in ((1, 0), (0, 1), (2, 0), (1, 1), (0, 2)):
        def integrand(log_inverse):
            shape = math.exp(-log_inverse)
            first, second = phase_integrals(shape)
            return shape * first**powers[0] * second**powers[1]
        values.append(simpson(integrand, 0, 55, panels))
    return values


def radial_integral(power, t, right_exponent, panels=256):
    """Evaluate ∫ y^p (1-y)^(b-1) (1-ty)^(b-1) dy."""
    if t == 0:
        return beta(power + 1, right_exponent)

    if right_exponent == 0.5 and t > 0.25:
        # w=sqrt(1-y)=sqrt((1-t)/t)*sinh(v) absorbs the near pole.
        scale = math.sqrt((1 - t) / t)
        limit = math.asinh(1 / scale)

        def integrand(q):
            w = scale * math.sinh(limit * (1 - q * q))
            return q * max(0.0, 1 - w * w)**power

        return 4 * limit / math.sqrt(t) * simpson(integrand, 0, 1, panels)

    def integrand(angle):
        sine, cosine = math.sin(angle), math.cos(angle)
        y = sine * sine
        return (2 * sine**(2 * power + 1) * cosine**(2 * right_exponent - 1)
                * (1 - t * y)**(right_exponent - 1))

    return simpson(integrand, 0, math.pi / 2, panels)


def pivot_coefficients(dimension, c_fixed, c_moving):
    inverse_sqrt = 2 / math.sqrt(math.pi) * math.exp(
        math.lgamma(dimension / 2) - math.lgamma((dimension - 1) / 2)
    )
    return (
        inverse_sqrt * (2 * c_fixed + c_moving) / (dimension - 1),
        inverse_sqrt * (dimension - 2) * c_moving / (dimension - 1),
    )


def shape_density(dimension, complement):
    b = (dimension - 4) / 2
    if dimension == 4:
        return 1.0
    if complement == 1:
        return 0.0
    t = complement**2
    return 2 * b * (b + 0.5) * (1 - t) * radial_integral(1, t, b)


def shape_estimator(dimension, complement, c_fixed, c_moving):
    alpha, beta_coefficient = pivot_coefficients(dimension, c_fixed, c_moving)
    first, second = phase_integrals(complement)
    if dimension == 4:
        return alpha * first + beta_coefficient * second
    b, t = (dimension - 4) / 2, complement**2
    norm = radial_integral(1, t, b)
    inverse = radial_integral(0.5, t, b) / norm
    root = radial_integral(1.5, t, b) / norm
    return alpha * inverse * first + beta_coefficient * root * second


def endpoint_constants(dimension, c_fixed, c_moving):
    scale = ((2 / math.pi) * (2 * c_fixed + c_moving) / (dimension - 1)
             * math.exp(2 * (math.lgamma(dimension / 2)
                             - math.lgamma((dimension - 1) / 2))))
    stationary = 3 * (dimension - 2) * c_moving / ((dimension - 1)
                                                  * (2 * c_fixed + c_moving))
    density_at_zero = 2 * (dimension - 3) / (dimension - 2)
    return scale, stationary, density_at_zero


def n9_second_moments(panels):
    """Compare phase, common-pivot-conditioned and shape-conditioned variance."""
    n, b, complement_dimension = 9, 2.5, 6
    alpha, beta_coefficient = pivot_coefficients(n, 1, 1)
    e_a, e_inverse_a = 3 / n, n - 2

    def integrands(log_inverse):
        shape = math.exp(-log_inverse)
        t = shape**2
        if t == 1:
            return (0, 0, 0)
        first, second = phase_integrals(shape)
        m = 1 - t
        if m <= 1e-6:
            j_plus, j_minus = 0.5 + m / 16, 0.5 + 3 * m / 16
        else:
            j_plus = (second - t * first) / m
            j_minus = (first - second) / m
        spherical_denominator = complement_dimension * (complement_dimension + 2)
        q2_constant = (first**2 + 2 * (j_plus**2 + j_minus**2)) / spherical_denominator
        q2_linear = (-2 * first * second - 4 * (j_plus**2 + t * j_minus**2)) / spherical_denominator
        q2_quadratic = (second**2 + 2 * (j_plus**2 + t**2 * j_minus**2)) / spherical_denominator
        e_leftover = 1 - e_a
        e_leftover_squared_over_a = e_inverse_a - 2 + e_a
        e_leftover_over_a = e_inverse_a - 1
        q2 = (q2_constant, q2_linear, q2_quadratic)
        cross = (
            e_a * first**2 + 2 * e_leftover * first**2 / complement_dimension,
            2 * first * second + 2 * (e_leftover_over_a - e_leftover)
            * first * second / complement_dimension,
            e_inverse_a * second**2 - 2 * e_leftover_over_a
            * second**2 / complement_dimension,
        )
        raw_coefficients = tuple(
            v + e_leftover_squared_over_a * q for v, q in zip(cross, q2)
        )
        conditioned_coefficients = (
            (alpha * first)**2,
            2 * alpha * beta_coefficient * first * second,
            (beta_coefficient * second)**2,
        )
        i0, i1, i2 = (radial_integral(power, t, b) for power in (0, 1, 2))
        i_half, i_three_halves = (radial_integral(power, t, b) for power in (0.5, 1.5))
        jacobian = 2 * b * (b + 0.5) * m * shape
        return (
            jacobian * sum(a * moment for a, moment in zip(raw_coefficients, (i0, i1, i2))),
            jacobian * sum(a * moment for a, moment in zip(conditioned_coefficients, (i0, i1, i2))),
            jacobian * ((alpha * first * i_half + beta_coefficient * second * i_three_halves)**2 / i1),
        )

    width = 55 / panels
    weighted = [[], [], []]
    for index in range(panels + 1):
        weight = 1 if index in (0, panels) else 4 if index % 2 else 2
        for sequence, value in zip(weighted, integrands(index * width)):
            sequence.append(weight * value)
    return tuple(math.fsum(seq) * width / 3 for seq in weighted)


class SchurConditioningTests(unittest.TestCase):
    def test_n4_exact_means_and_variance_reduction(self):
        coarse = n4_moment_stats(4096)
        fine = n4_moment_stats(8192)
        for left, right in zip(coarse, fine):
            self.assertAlmostEqual(left, right, places=7)
        l0, q0, ll, lq, qq = fine
        alpha, beta_coefficient = pivot_coefficients(4, 1, 1)
        mean = (8 / 3)
        self.assertAlmostEqual(l0, math.pi / 2, places=8)
        self.assertAlmostEqual(q0, math.pi / 4, places=8)
        self.assertAlmostEqual(alpha * l0 + beta_coefficient * q0, mean, places=8)
        raw = 2 * ll + 2 * lq + 0.75 * qq - mean**2
        conditioned = alpha**2 * ll + 2 * alpha * beta_coefficient * lq + beta_coefficient**2 * qq - mean**2
        self.assertAlmostEqual(raw, 1.39440589569548, places=8)
        self.assertAlmostEqual(conditioned, 0.49212585674246, places=8)

    def test_n4_actual_survival_at_large_thresholds(self):
        scale, shift, density = endpoint_constants(4, 1, 1)
        self.assertAlmostEqual(scale, 8 / math.pi**2, places=14)
        for log_inverse in (12, 18, 23):
            complement = math.exp(-log_inverse)
            threshold = shape_estimator(4, complement, 1, 1)
            # Both K and E are monotone in modulus in opposite directions,
            # but the derivative of their weighted sum is nonnegative.
            # Consequently the survival above this threshold is complement.
            scaled_survival = math.exp(-log_inverse + threshold / scale)
            self.assertAlmostEqual(scaled_survival, 4 * density * math.exp(shift), places=7)

    def test_n5_and_n9_normalization_and_marked_means(self):
        for dimension, weights in ((5, (1.1, 0.7)), (9, (2.4, 0.8))):
            def transformed(r, calculate_mean):
                if r in (0, 1):
                    return 0.0
                left, right = r**4, (1 - r)**4
                complement = left / (left + right)
                if complement in (0, 1):
                    return 0.0
                jacobian = 4 * r**3 * (1 - r)**3 / (left + right)**2
                value = shape_density(dimension, complement) * jacobian
                return value * shape_estimator(dimension, complement, *weights) if calculate_mean else value

            mass = simpson(lambda q: transformed(q, False), 0, 1, 512)
            mean = simpson(lambda q: transformed(q, True), 0, 1, 512)
            expected = 2 * (dimension - 2) * sum(weights) / (dimension - 1)
            self.assertAlmostEqual(mass, 1, places=7)
            self.assertAlmostEqual(mean, expected, places=7)

    def test_n5_and_n9_exponential_log_and_prefactor(self):
        for dimension, weights in ((5, (0.4, 1.3)), (9, (1.5, 2.0))):
            scale, shift, density = endpoint_constants(dimension, *weights)
            for complement in (1e-4, 1e-6, 1e-8):
                threshold = shape_estimator(dimension, complement, *weights)
                cdf = simpson(lambda q: shape_density(dimension, q), 0, complement, 16)
                adjusted = math.log(cdf) + threshold / scale
                self.assertAlmostEqual(adjusted, math.log(4 * density) + shift, places=5)

    def test_n5_at_the_opposite_shape_boundary(self):
        b = 0.5
        t = 1 - 1e-10
        norm = radial_integral(1, t, b)
        self.assertGreater(norm, 20)
        inverse = radial_integral(0.5, t, b) / norm
        root = radial_integral(1.5, t, b) / norm
        self.assertTrue(1 < inverse < 1.05)
        self.assertTrue(0.95 < root < 1)

    def test_n9_variances_after_each_conditioning_step(self):
        coarse = n9_second_moments(1024)
        fine = n9_second_moments(2048)
        expected = (4.207372573, 1.779114533, 0.713731941)
        for a, b, reference in zip(coarse, fine, expected):
            self.assertAlmostEqual(a, b, delta=1e-5)
            self.assertAlmostEqual(b - 3.5**2, reference, places=6)


    def test_large_n_shape_cdf_sanity(self):
        dimension = 1001
        for complement in (0.2, 0.5, 0.8):
            computed = simpson(lambda s: shape_density(dimension, s), 0, complement, 128)
            limit = 2 * complement / (1 + complement**2)
            self.assertAlmostEqual(computed, limit, delta=0.001)


if __name__ == "__main__":
    unittest.main()
