"""Exact checks for finite coefficients and the growing-rank cubic scale."""

# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from unittest import TestCase, main


def rising(x, degree):
    value = F(1)
    for offset in range(degree):
        value *= x + offset
    return value


def finite_coefficients(rank, ambient, moving):
    """Normalize the positive radial contribution at balance to one."""
    alpha = F(rank * moving, 2)
    upper_power = F(ambient - moving - rank - 1, 2)
    eta = rank * upper_power + 1
    negative_factor = F(3, rank + 2) + (2 * alpha + F(1, 2)) / (eta - 2)
    positive_factor = F(1, rank + 2) + (2 * alpha + F(3, 2)) / (eta - 2)
    negative_weight = positive_factor / negative_factor

    def normalized_covariance(power, degree):
        # T has Beta(alpha, eta), h(T)=(T/(1-T))**degree. Multiplying
        # by T**power changes alpha to alpha+power in the normalized law.
        denominator = rising(eta - degree, degree)
        return (rising(alpha + power, degree) - rising(alpha, degree)) / denominator

    def radial(degree):
        return -upper_power / degree * (
            negative_weight * normalized_covariance(F(-1, 2), degree)
            + normalized_covariance(F(1, 2), degree)
        )

    quadratic = radial(2) + (3 * negative_weight - 1) / (4 * rank * (rank + 2))
    cubic = radial(3) + (1 - 5 * negative_weight) / (2 * rank * (rank + 2) * (rank + 4))
    mark_ratio = negative_weight * F(ambient - 1, moving - 1)
    mark_ratio *= (alpha - F(1, 2)) / (alpha + eta - F(1, 2))
    return quadratic, cubic, mark_ratio


class GrowingRankChecks(TestCase):
    def test_exact_quadratic_cancellation_by_beta_moments(self):
        for rank, ambient, moving in ((3, 1100, 100), (31, 9000, 4000), (64, 4096000, 3072000)):
            quadratic, _, ratio = finite_coefficients(rank, ambient, moving)
            self.assertEqual(quadratic, 0)
            self.assertGreaterEqual(ratio, F(1, rank - 1))

    def test_cubic_coefficient_scale_at_distinct_aspect_ratios(self):
        for gamma in (F(1, 4), F(1, 2), F(3, 4)):
            limit = -gamma / (2 * (1 - gamma))
            errors = []
            for rank in (128, 512, 2048):
                ambient = rank**4
                _, cubic, _ = finite_coefficients(rank, ambient, int(gamma * ambient))
                errors.append(abs(rank**2 * cubic - limit))
            self.assertLess(errors[-1], errors[0] / 10)
            self.assertLess(errors[-1], F(1, 100))

    def test_exact_gaussian_cubic_variance_and_scaled_constant(self):
        for gamma in (F(1, 4), F(1, 2), F(3, 4)):
            rank = 4096
            ambient = rank**4
            scale = (1 - gamma) / gamma
            _, cubic, _ = finite_coefficients(rank, ambient, int(gamma * ambient))
            dimension = rank * (rank + 1) // 2 - 1
            gaussian_variance = F(12 * dimension * (rank - 2) * (rank + 4), rank)
            scaled = rank * cubic**2 * scale**3 * gaussian_variance
            self.assertLess(abs(scaled / (F(3, 2) * scale) - 1), F(1, 100))


if __name__ == "__main__":
    main()
