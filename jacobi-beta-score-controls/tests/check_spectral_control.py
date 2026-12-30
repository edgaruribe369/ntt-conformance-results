"""Exact-arithmetic checks for proportional Haar score controls."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
import unittest


def raw_beta_moment(m, p, degree):
    """Moment of the Haar projection of a single unit vector."""
    moment = F(1)
    for index in range(degree):
        moment *= F(p + 2 * index, m + 2 * index)
    return moment


def trace_moments(m, p, rank):
    """Exact first two radial moments and the unnormalized spectral radius."""
    gamma = F(p, m)
    diagonal_square = raw_beta_moment(m, p, 2)
    diagonal_variance = diagonal_square - gamma**2
    radial_variance = diagonal_variance * F(m - rank, rank * (m - 1))
    spectrum_second = diagonal_square + F(rank - 1, m - 1) * (gamma - diagonal_square)
    return radial_variance, spectrum_second


def symmetric_covariance():
    """Compute Fourier inner products in the gamma=1/2, rho=1/4 case."""
    # Each row contains the coefficient of sqrt(3) at k=1 and k=3,
    # and the purely rational coefficient at k=2.
    psi = (F(5, 72), -F(1, 18), -F(1, 54))
    second_shape = (-F(1, 8), F(3, 16), F(0))
    third_shape = (-F(3, 64), F(0), F(3, 64))

    def overlap(first, second):
        return 2 * sum(weight * a * b for weight, a, b in zip((3, 2, 9), first, second))

    # The full resolvent trace has geometric coefficients above k=3.
    variance_psi = overlap(psi, psi)
    geometric_remainder = (F(1, 3) / (1 - F(1, 3))**2
                           - sum(k * F(1, 3)**k for k in (1, 2, 3)))
    variance_psi += 2 * F(1, 36) * geometric_remainder
    return (
        variance_psi, overlap(psi, second_shape), overlap(second_shape, second_shape),
        overlap(psi, third_shape), overlap(second_shape, third_shape),
        overlap(third_shape, third_shape),
    )


def symmetric_residual_components():
    """Variance of the mutually orthogonal first three Gaussian chaoses."""
    vx, xy, vy, xt, yt, vt = symmetric_covariance()
    linear = (-F(15, 64), F(45, 32), -F(2))
    a, b, c = linear
    linear_variance = (a*a*vx + b*b*vy + c*c*vt
                       + 2*a*b*xy + 2*a*c*xt + 2*b*c*yt)
    # Isserlis gives Var(XY)=Vx*Vy+Cov(X,Y)^2 and
    # Cov(XY,X^2)=2 Vx Cov(X,Y).
    quadratic_variance = (
        9 * (vx*vy + xy**2) + 2*F(3, 16)**2 * vx**2 + 4*F(9, 16)*vx*xy
    )
    cubic_variance = 24 * vx**3
    return linear_variance, quadratic_variance, cubic_variance


def refined_constants():
    """Project the residual law on the two limiting score controls."""
    vx, xy, vy, xt, yt, _ = symmetric_covariance()
    a, b, c = -F(15, 64), F(45, 32), -F(2)
    cov_wx = a*vx + b*xy + c*xt
    cov_wy = a*xy + b*vy + c*yt
    cov_wquadratic = -6*vx*xy - F(3, 8)*vx**2
    cov_wq = (cov_wx + cov_wy)/2 + cov_wquadratic
    cov_xq = (vx + xy)/2
    var_q = 2*vx**2 + (vx + vy + 2*xy)/4

    var_q_perp = var_q - cov_xq**2/vx
    cov_wq_perp = cov_wq - cov_wx*cov_xq/vx
    second = cov_wq_perp/var_q_perp
    first = (cov_wx-second*cov_xq)/vx
    minimum = (sum(symmetric_residual_components()) - cov_wx**2/vx
               - cov_wq_perp**2/var_q_perp)
    return first, second, minimum


class SpectralControlChecks(unittest.TestCase):
    def test_exact_projection_and_radial_moments(self):
        for m, p, rank in ((40, 20, 10), (60, 20, 12), (48, 36, 8)):
            gamma = F(p, m)
            sigma2 = raw_beta_moment(m, p, 2) - gamma**2
            radial_variance, spectrum_second = trace_moments(m, p, rank)
            self.assertEqual(raw_beta_moment(m, p, 1), gamma)
            self.assertEqual(sigma2, 2*gamma*(1-gamma)/(m+2))
            # E[(q-gamma)^2] = E[(t-gamma)^2] + E[t^2 h2] * 2/(r+2).
            self.assertEqual(
                sigma2,
                radial_variance + F(2, rank+2)*(spectrum_second-gamma**2-radial_variance),
            )
            self.assertEqual(
                spectrum_second-gamma**2-(rank+2)*sigma2/2,
                -sigma2*F(m-rank, 2*(m-1)),
            )

    def test_symmetric_fourier_trace_covariances(self):
        self.assertEqual(
            symmetric_covariance(),
            (F(5, 96), -F(3, 32), F(15, 64), -F(9, 256), F(9, 256), F(27, 512)),
        )

    def test_symmetric_residual_chaos_variance(self):
        parts = symmetric_residual_components()
        self.assertEqual(parts, (F(66633, 131072), F(23353, 131072), F(125, 36864)))
        self.assertEqual(sum(parts), F(406937, 589824))



    def test_three_taylor_control_variance(self):
        vx, xy, vy, _, _, _ = symmetric_covariance()
        linear_x, linear_y, quadratic = -F(15, 64), F(45, 32), F(45, 16)
        variance = (linear_x**2*vx + linear_y**2*vy + 2*linear_x*linear_y*xy
                    + 2*quadratic**2*vx**2)
        self.assertEqual(variance, F(37425, 65536))

    def test_refined_two_control_optimum(self):
        self.assertEqual(
            refined_constants(),
            (F(14913, 32192), F(37803, 8048), F(1926037, 18542592)),
        )


if __name__ == "__main__":
    unittest.main()
