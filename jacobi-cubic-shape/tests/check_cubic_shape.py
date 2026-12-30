"""Independent deterministic checks of the cubic rank-three shape limit."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import math
import unittest


def simpson(function, begin, end, panels=1200):
    step = (end - begin) / panels
    return step / 3 * math.fsum(
        (1 if index in (0, panels) else 4 if index % 2 else 2)
        * function(begin + step * index)
        for index in range(panels + 1)
    )


def gamma_ratio(x, y):
    return math.exp(math.lgamma(x) - math.lgamma(y))


def trace_moment(m, p, shape, exponent):
    rank = len(shape)
    deficit = m - p
    alpha = rank * p / 2
    edge = (deficit - rank - 1) / 2
    beta = rank * edge + 1
    center = alpha / (alpha + beta)
    width = math.sqrt(center * (1 - center) / (alpha + beta + 1))

    def density(z):
        trace = center + width * z
        log_density = (alpha - 1) * math.log(trace / center)
        log_density += (beta - 1) * math.log((1 - trace) / (1 - center))
        log_density += edge * math.fsum(
            math.log1p(-trace * axis / (1 - trace)) for axis in shape
        )
        return math.exp(log_density)

    normalizer = simpson(density, -12, 12, 400)
    numerator = simpson(
        lambda z: density(z) * (center + width * z) ** exponent,
        -12,
        12,
        400,
    )
    return numerator / normalizer


def exact_estimator(m, shape_amplitude, common_weight, moving_weight):
    """At gamma one half, the shape (2a,-a,-a) has a one-axis integral."""
    p = m // 2
    shape = (2 * shape_amplitude, -shape_amplitude, -shape_amplitude)
    common = (1 - 1 / m) * gamma_ratio(p / 2, (p - 1) / 2)
    common *= gamma_ratio((m - 1) / 2, m / 2)
    inverse_coefficient = (3 * common_weight + moving_weight) * common / 2
    root_coefficient = moving_weight * common * (m - 1) / (p - 1)

    def angular(exponent):
        return simpson(
            lambda u: (1 + shape_amplitude * (3 * u * u - 1)) ** exponent,
            0,
            1,
            400,
        )

    inverse_part = inverse_coefficient * angular(-0.5) * trace_moment(m, p, shape, -0.5)
    root_part = root_coefficient * angular(0.5) * trace_moment(m, p, shape, 0.5)
    return inverse_part + root_part


class CubicShapeChecks(unittest.TestCase):
    def test_quadratic_cancellation_and_cubic_coefficient(self):
        rank = 3
        gamma = beta = 0.5
        inverse_coefficient, root_coefficient = 11 / 13, 1
        quadratic = gamma * (inverse_coefficient - root_coefficient) / (2 * rank * beta)
        quadratic += (3 * inverse_coefficient - root_coefficient) / (4 * rank * (rank + 2))
        cubic = gamma**2 * (inverse_coefficient - root_coefficient) / (2 * rank * beta**2)
        cubic += (root_coefficient - 5 * inverse_coefficient) / (2 * rank * (rank + 2) * (rank + 4))
        self.assertAlmostEqual(quadratic, 0.0, places=14)
        self.assertAlmostEqual(cubic, -8 / 195, places=14)

    def test_odd_shape_difference_against_direct_quadrature(self):
        estimates = []
        for m in (1024, 4096, 16384):
            shape_amplitude = 1.25 / math.sqrt(m)
            positive = exact_estimator(m, shape_amplitude, 3 / 13, 1)
            negative = exact_estimator(m, -shape_amplitude, 3 / 13, 1)
            cubic_shape = 6 * shape_amplitude**3
            estimates.append((positive - negative) / (2 * cubic_shape))
        expected = -8 / 195
        self.assertLess(abs(estimates[-1] - expected), 1.5e-4)
        self.assertLess(abs(estimates[-1] - expected), abs(estimates[0] - expected) / 4)

    def test_weight_tuned_centering_against_exact_mean(self):
        common_weight, moving_weight = 3 / 13, 1
        scaled_errors = []
        for m in (1024, 4096, 16384):
            balanced = exact_estimator(m, 0, common_weight, moving_weight)
            mean = (1 - 1 / m) * ((3 * common_weight + moving_weight) / 2 + moving_weight)
            self.assertLess(abs(mean - balanced) * m**2, 3.0)
            scaled_errors.append(abs(mean - balanced) * m ** 1.5)
        self.assertLess(scaled_errors[-1], scaled_errors[0] / 3)

    def test_traceless_goe3_cubic_variance(self):
        diagonal_variance, diagonal_covariance = 4 / 3, -2 / 3
        wick_product = (
            diagonal_variance**3
            + 6 * diagonal_variance * diagonal_covariance**2
            + 8 * diagonal_covariance**3
        )
        wick_cubic_variance = 9 * wick_product + 18 * 4 + 36
        radial_uniform_variance = 2**3 * 5 * 7 * 9 / 18
        self.assertAlmostEqual(wick_cubic_variance, 140.0)
        self.assertAlmostEqual(wick_cubic_variance, radial_uniform_variance)


if __name__ == "__main__":
    unittest.main()
