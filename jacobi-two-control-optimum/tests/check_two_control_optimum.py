"""Exact checks of the first two beta controls in proportional Haar scores."""

# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from math import factorial
import unittest


def fourier_covariances(gamma, rho):
    """Return the covariances of X, Y and the normalized cubic shape trace."""
    beta = 1 - gamma
    width_scale = beta * (1 - rho)
    geometric_ratio = gamma * rho / width_scale
    shape_second = rho * beta / gamma
    shape_third = rho**2 * beta * (1 - 2 * gamma) / gamma**2
    shift = rho * (1 - 2 * gamma) / gamma
    dilation = 2 * width_scale / gamma

    # Each entry is a cosine coefficient divided by geometric_ratio**(k/2).
    # The resolvent contributes the same scaled coefficient beyond mode 3.
    resolvent = -width_scale * (1 - geometric_ratio)**2
    x = (width_scale + resolvent, resolvent, resolvent)
    y = (-2 * width_scale * rho / gamma, width_scale**2 / gamma**2, F(0))
    t = (
        3 * shift**2 * dilation / 2
        + 3 * dilation**3 * geometric_ratio / 8
        - 3 * (shape_second + shape_third) * width_scale / gamma,
        3 * shift * dilation**2 / 4,
        dilation**3 / 8,
    )

    def overlap(first, second):
        return 2 * sum(
            k * geometric_ratio**k * a * b
            for k, (a, b) in enumerate(zip(first, second), start=1)
        )

    tail = geometric_ratio / (1 - geometric_ratio)**2 - sum(
        k * geometric_ratio**k for k in (1, 2, 3)
    )
    return (
        overlap(x, x) + 2 * resolvent**2 * tail,
        overlap(x, y),
        overlap(y, y),
        overlap(x, t),
        overlap(y, t),
        overlap(t, t),
    )


def optimal_cubic_constant(gamma, rho):
    """Variance of the cubic conditional moment after the optimal two controls."""
    v_x, c_xy, v_y, c_xt, c_yt, v_t = fourier_covariances(gamma, rho)
    shape_second = rho * (1 - gamma) / gamma
    v_y_perp = v_y - c_xy**2 / v_x
    v_t_perp = v_t - c_xt**2 / v_x
    c_yt_perp = c_yt - c_xy * c_xt / v_x

    square_coefficient = 6 * gamma**2 * c_xy / v_x + 12 * gamma * shape_second
    variance = (
        6 * v_x**3
        + 36 * gamma**4 * v_x * v_y_perp
        + 2 * square_coefficient**2 * v_x**2
        + 64 * gamma**6 * v_t_perp
    )
    covariance = (
        2 * square_coefficient * v_x**2 + 16 * gamma**5 * c_yt_perp
    )
    control_variance = 2 * v_x**2 + 4 * gamma**4 * v_y_perp
    return variance - covariance**2 / control_variance


def binomial(exponent, degree):
    value = F(1)
    for index in range(degree):
        value *= exponent - index
    return value / factorial(degree)


def score_coefficient(gamma, inverse_mass, moving_mass, degree):
    return (
        inverse_mass * binomial(F(-1, 2), degree)
        + moving_mass * binomial(F(1, 2), degree)
    ) / gamma**degree


def special_mark_weights(gamma, rho, rank):
    """First two control weights for the vanishing-cubic mark, in moving units."""
    shape_second = rho * (1 - gamma) / gamma
    shape_third = rho**2 * (1 - gamma) * (1 - 2 * gamma) / gamma**2
    f1, f2, _, f4, f5 = [
        score_coefficient(gamma, F(1, 5), F(1), degree)
        for degree in range(1, 6)
    ]
    return (
        f1 + (32 * gamma**3 * shape_third * f4 + 60 * gamma**4 * shape_second**2 * f5)
        / rank**2,
        f2 + 12 * gamma**2 * shape_second * f4 / rank,
    )


class TwoControlChecks(unittest.TestCase):
    def test_symmetric_fourier_covariance(self):
        self.assertEqual(
            fourier_covariances(F(1, 2), F(1, 4)),
            (F(5, 96), -F(3, 32), F(15, 64), -F(9, 256), F(9, 256), F(27, 512)),
        )

    def test_symmetric_optimum_in_score_units(self):
        gamma = F(1, 2)
        rho = F(1, 4)
        f3 = score_coefficient(gamma, F(1), F(1), 3)
        floor = f3**2 * optimal_cubic_constant(gamma, rho)
        self.assertEqual(floor, F(1926037, 18542592))
        self.assertEqual(floor / (4 * rho**6), F(1926037, 18108))

    def test_third_chaos_remains_after_regression(self):
        for gamma, rho in [(F(1, 2), F(1, 4)), (F(1, 3), F(1, 5)),
                           (F(5, 8), F(1, 8))]:
            vx, _, _, _, _, _ = fourier_covariances(gamma, rho)
            self.assertGreater(optimal_cubic_constant(gamma, rho), 6 * vx**3)

    def test_special_mark_cancels_cubic_and_adjusts_two_weights(self):
        gamma, rho, rank = F(1, 2), F(1, 4), 64
        self.assertEqual(score_coefficient(gamma, F(1, 5), F(1), 3), 0)
        self.assertEqual(score_coefficient(gamma, F(1, 5), F(1), 4), F(1, 4))
        self.assertEqual(
            special_mark_weights(gamma, rho, rank),
            (F(4, 5) - F(21, 128 * rank**2), -F(1, 5) + F(3, 16 * rank)),
        )


if __name__ == "__main__":
    unittest.main()
