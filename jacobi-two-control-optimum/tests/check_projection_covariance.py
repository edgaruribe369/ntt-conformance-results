"""Exact Fourier covariance and two-feature Gaussian projection checks."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from unittest import TestCase, main


def gaussian_entries(gamma, rho):
    """Each kth Fourier coefficient is the listed rational times s**(k/2)."""
    beta = 1 - gamma
    base = beta * (1 - rho)
    s = gamma * rho / base
    e = rho * (1 - 2 * gamma)
    h = rho * beta / gamma
    h3 = rho**2 * beta * (1 - 2 * gamma) / gamma**2
    tail = -base * (1 - s)**2
    x = (base + tail, tail, tail)
    y = (-2 * base * rho / gamma, base**2 / gamma**2, F(0))
    z = (
        3 * (e**2 * base + base**3 * s) / gamma**3
        - 3 * (h + h3) * base / gamma,
        3 * e * base**2 / gamma**3,
        base**3 / gamma**3,
    )

    def cov(left, right):
        return sum(2 * k * s**k * a * b for k, (a, b) in
                   enumerate(zip(left, right), 1))

    var_x = cov(x, x) + 2 * tail**2 * (
        s / (1 - s)**2 - sum(k * s**k for k in range(1, 4))
    )
    return (var_x, cov(x, y), cov(y, y), cov(x, z), cov(y, z), cov(z, z))


def optimal_cubic_floor(gamma, rho):
    var_x, cov_xy, var_y, cov_xz, cov_yz, var_z = gaussian_entries(gamma, rho)
    var_y_residual = var_y - cov_xy**2 / var_x
    var_z_residual = var_z - cov_xz**2 / var_x
    cov_residual = cov_yz - cov_xy * cov_xz / var_x
    h = rho * (1 - gamma) / gamma
    a = 6 * gamma**2 * cov_xy / var_x + 12 * gamma * h
    square = 2 * var_x**2
    third = 6 * var_x**3
    mixed = 36 * gamma**4 * var_x * var_y_residual
    regression = (a * square + 16 * gamma**5 * cov_residual)**2
    residual = (a**2 * square + 64 * gamma**6 * var_z_residual
                - regression / (square + 4 * gamma**4 * var_y_residual))
    return third, mixed, residual


class RegressionChecks(TestCase):
    def test_symmetry_worked_covariances(self):
        self.assertEqual(gaussian_entries(F(1, 2), F(1, 4)), (
            F(5, 96), F(-3, 32), F(15, 64),
            F(-9, 256), F(9, 256), F(27, 512),
        ))

    def test_symmetric_two_feature_floor(self):
        # Equal inverse-root and root masses b=1 give f3=-2 at gamma=1/2.
        pieces = optimal_cubic_floor(F(1, 2), F(1, 4))
        self.assertEqual(4 * sum(pieces), F(1926037, 18542592))
        self.assertEqual(4 * pieces[0], F(125, 36864))

    def test_orthogonal_parts_nonnegative(self):
        for gamma, rho in ((F(1, 3), F(1, 6)), (F(2, 3), F(1, 10)),
                           (F(5, 9), F(2, 11))):
            third, mixed, residual = optimal_cubic_floor(gamma, rho)
            self.assertGreater(third, 0)
            self.assertGreater(mixed, 0)
            self.assertGreaterEqual(residual, 0)


if __name__ == "__main__":
    main()
