# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Independent scalar ridge derivatives when one eigenvalue is nonunit."""

import math
from unittest import TestCase

from scipy.integrate import quad
from scipy.special import beta, poch


def scaled_derivative(field_dimension, n, d, log_inverse_ridge):
    """Integrate the differentiated one-eigenvalue law on logarithmic panels."""
    rank = n - 1
    a = field_dimension * (rank - d + 1) / 2
    b = field_dimension * d / 2
    s = a - 0.5
    m = math.ceil(s)
    h = d - 1
    ridge = math.exp(-log_inverse_ridge)
    if m == s:
        normalization = 1 / log_inverse_ridge
        predicted = (-1)**m * poch(0.5, m) * h / beta(a, b)
    else:
        normalization = ridge**(m - s)
        predicted = (-1)**m * poch(0.5, m) * h / beta(a, b) * beta(a, m - s)

    def derivative_product(x, order):
        return (-1)**order * sum(
            math.comb(order, i) * poch(h / 2, i) * poch(0.5, order - i)
            / ((1 + ridge)**(h / 2 + i) * (x + ridge)**(order - i + 0.5))
            for i in range(order + 1)
        )

    def transformed(polar):
        x = math.exp(-polar)
        value = (h + x + d * ridge) * derivative_product(x, m)
        if m:
            value += m * d * derivative_product(x, m - 1)
        return normalization * value * math.exp(-a * polar) * (1 - x)**(b - 1)

    bounds = (0, log_inverse_ridge, log_inverse_ridge + 50)
    measured = sum(quad(transformed, lo, hi, epsabs=1e-10)[0]
                   for lo, hi in zip(bounds, bounds[1:])) / beta(a, b)
    return measured, predicted


class CodimensionOneHardEdgeTests(TestCase):
    def test_real_higher_order_fractional_derivative(self):
        measured, predicted = scaled_derivative(1, 7, 3, 28)
        self.assertAlmostEqual(predicted, 7.5)
        self.assertAlmostEqual(measured, predicted, delta=0.001)

    def test_complex_higher_order_fractional_derivative(self):
        measured, predicted = scaled_derivative(2, 6, 3, 28)
        self.assertAlmostEqual(predicted, -120)
        self.assertAlmostEqual(measured, predicted, delta=0.01)

    def test_real_logarithmic_derivative(self):
        measured, predicted = scaled_derivative(1, 6, 3, 160)
        self.assertAlmostEqual(predicted, -8 / math.pi)
        self.assertAlmostEqual(measured, predicted, delta=0.04)

    def test_complex_trace_tail_when_only_one_eigenvalue_varies(self):
        from scipy.special import betainc

        level = 1000
        hard_trace = 2
        root = 2 * hard_trace / (level + math.sqrt(level**2 - 4 * hard_trace))
        a, b = 3, 3
        left = level**(2*a) * betainc(a, b, root**2)
        right = hard_trace**(2*a) / (a * beta(a, b))
        self.assertAlmostEqual(right, 640)
        self.assertAlmostEqual(left, right, delta=0.01)
