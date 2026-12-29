"""Independent scalar checks of finite-dimensional and large-dimension laws."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import cos, exp, fsum, lgamma, log, log1p, pi, sqrt
import unittest


def beta_log(a, b):
    """Logarithm of the Euler beta integral."""
    return lgamma(a) + lgamma(b) - lgamma(a + b)


def integrate(function, lower, upper, panels=1024):
    """Composite Simpson integration on a compact interval."""
    step = (upper - lower) / panels
    middle = fsum((2 if i % 2 == 0 else 4) * function(lower + i * step)
                  for i in range(1, panels))
    return step / 3 * (function(lower) + function(upper) + middle)


def conditional_trace_moments(m, p, h):
    """Numerical real Jacobi trace moments at squared relative gap h."""
    q = m - p
    alpha, beta = p, q - 2
    mode = (alpha - 1) / (alpha + beta - 2)
    sd = sqrt(alpha * beta / ((alpha + beta)**2 * (alpha + beta + 1)))
    upper_support = 1 / (1 + sqrt(h))
    lower = max(-14.0, -mode / sd)
    upper = min(14.0, (upper_support - mode) / sd)

    def kernel(x, power):
        tau = mode + sd * x
        if tau <= 0.0 or tau >= upper_support:
            return 0.0
        log_density = ((alpha - 1) * log(tau / mode)
                       + (beta - 1) * log((1 - tau) / (1 - mode)))
        tilt = h * (tau / (1 - tau))**2
        log_density += (q - 3) / 2 * log1p(-tilt)
        return tau**power * exp(log_density)

    normalizer = integrate(lambda x: kernel(x, 0.0), lower, upper)
    return tuple(integrate(lambda x: kernel(x, power), lower, upper) / normalizer
                 for power in (-0.5, 0.5))


def exact_trace_moments_at_zero(m, p):
    """Real Jacobi trace moments at zero relative gap via beta identities."""
    q = m - p
    return tuple(exp(beta_log(p + power, q - 2) - beta_log(p, q - 2))
                 for power in (-0.5, 0.5))


def coefficients(m, p, c1, c2):
    """Schur and angular radial prefactors in real dimensions."""
    a_root = exp(beta_log(2, (m - 2) / 2) - beta_log(1.5, (m - 2) / 2))
    minus = exp(beta_log(0.5, (p - 2) / 2) - beta_log(1, (p - 2) / 2))
    plus = exp(beta_log(1.5, (p - 2) / 2) - beta_log(1, (p - 2) / 2))
    return a_root * (c1 + c2 / 2) * minus, a_root * (m - 1) * c2 * plus / 2


def real_estimator(m, p, h, c1, c2):
    """Evaluate the conditioned estimator by independent scalar quadratures."""
    if h == 0:
        traces = exact_trace_moments_at_zero(m, p)
        phase = (1.0, 1.0)
    else:
        traces = conditional_trace_moments(m, p, h)
        z = sqrt(h)
        phase = tuple(integrate(lambda theta: (1 + z * cos(2 * theta))**power,
                                0.0, pi, 128) / pi
                      for power in (-0.5, 0.5))
    return fsum(a * b * c for a, b, c in zip(coefficients(m, p, c1, c2),
                                              traces, phase))


def real_codimension_one_estimator(m, loss, c1, c2):
    """Real boundary estimator when the larger compression eigenvalue is one."""
    angular = tuple(integrate(lambda theta: (1 - loss * cos(theta)**2)**power,
                              0.0, pi, 128) / pi
                    for power in (-0.5, 0.5))
    return fsum(a * b for a, b in zip(coefficients(m, m - 1, c1, c2), angular))


class ShapeLimitTests(unittest.TestCase):

    def test_normalized_real_wishart_shape_from_independent_row_geometry(self):
        for p in (2, 3, 8, 32):
            for k in (1, 2, 4):
                row_norm_moment = beta_log(p / 2 + k, p / 2 + k) - beta_log(p / 2, p / 2)
                directional_moment = (beta_log(0.5, (p - 1) / 2 + k)
                                      - beta_log(0.5, (p - 1) / 2))
                observed = exp(k * log(4) + row_norm_moment + directional_moment)
                self.assertAlmostEqual(observed, (p - 1) / (p - 1 + 2 * k), places=12)

    def test_real_shape_derivative_when_both_jacobi_sizes_grow(self):
        m = 10_000
        for gamma, c1, c2 in ((0.25, 1.0, 1.0), (0.6, 0.7, 0.2)):
            p = int(m * gamma)
            baseline = real_estimator(m, p, 0, c1, c2)
            theory = (3 * c1 + c2) / 8 + c1 * gamma / (1 - gamma)
            for local_h in (0.5, 2.0, 4.0):
                difference = real_estimator(m, p, local_h / m, c1, c2) - baseline
                self.assertAlmostEqual(m * difference / local_h, theory, delta=0.003)

    def test_exact_mean_centering_matches_the_real_exponential_limit(self):
        m = 12_000
        for gamma, c1, c2 in ((0.25, 1.0, 1.0), (0.5, 0.0, 1.0), (0.75, 1.0, 0.0)):
            p = int(m * gamma)
            mean = 2 * (m - 1) * (c1 + c2) / m
            observed = m * (mean - real_estimator(m, p, 0, c1, c2))
            theory = (3 * c1 + c2) * (1 - gamma) / (4 * gamma) + 2 * c1
            self.assertAlmostEqual(observed, theory, delta=0.003)

    def test_pure_moving_axis_boundary_loses_first_order_variation(self):
        m = 2_000
        baseline = real_codimension_one_estimator(m, 0.0, 0.0, 1.0)
        mean = 2 * (m - 1) / m
        self.assertAlmostEqual(m * m * (mean - baseline), 0.25, delta=0.01)
        for exp_sample in (0.25, 0.8, 2.5):
            conditioned = real_codimension_one_estimator(m, 2 * exp_sample / m, 0.0, 1.0)
            observed = m * m * (conditioned - mean)
            predicted = 3 * exp_sample**2 / 8 - exp_sample / 2 - 1 / 4
            self.assertAlmostEqual(observed, predicted, delta=0.015)


if __name__ == "__main__":
    unittest.main(verbosity=2)
