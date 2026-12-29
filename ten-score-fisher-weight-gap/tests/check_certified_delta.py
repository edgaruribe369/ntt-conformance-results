# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Enclose the angular trace improvement with rational interval arithmetic."""

from fractions import Fraction
from math import isqrt
from unittest import TestCase


SCALE = 10**12


def sqrt_edge(value, upper):
    low = isqrt(value.numerator * SCALE**2 // value.denominator)
    return Fraction(low + int(upper), SCALE)


def floor_scaled(value):
    return value.numerator * SCALE // value.denominator


def u_at(x):
    return ((1 - x * x) / (1 + x * x))**2


def trace_edges(low, high, beta):
    axial_low, axial_high = 1 + beta * low, 1 + beta * high
    planar_low, planar_high = 1 + beta * (1 - high) / 2, 1 + beta * (1 - low) / 2
    numerator_low = (4 + 2 * low) * planar_low + (4 - high) * axial_low
    numerator_high = (4 + 2 * high) * planar_high + (4 - low) * axial_high
    denominator_low = sqrt_edge((1 + low) * axial_low * planar_low, False)
    denominator_high = sqrt_edge((1 + high) * axial_high * planar_high, True)
    return numerator_low / denominator_high, numerator_high / denominator_low


def improvement_edges(parts):
    # theta=2 atan(x) sends [0,1] to [0,pi/2] with u=cos(theta)^2.
    low_total = high_total = 0
    x_low = Fraction(0)
    u_high = u_at(x_low)
    for index in range(1, parts + 1):
        x_high = Fraction(index, parts)
        u_low = u_at(x_high)
        base_low, base_high = trace_edges(u_low, u_high, Fraction(0))
        tuned_low, tuned_high = trace_edges(u_low, u_high, Fraction(3, 4))
        delta_low, delta_high = base_low - tuned_high, base_high - tuned_low
        j_low, j_high = 2 / (1 + x_high**2), 2 / (1 + x_low**2)
        candidates = [d * j for d in (delta_low, delta_high) for j in (j_low, j_high)]
        low_total += floor_scaled(min(candidates))
        high_total += floor_scaled(max(candidates)) + 1
        x_low, u_high = x_high, u_low
    return Fraction(low_total, SCALE * parts), Fraction(high_total, SCALE * parts)


def _bounds_product(left, right):
    values = [a * b for a in left for b in right]
    return min(values), max(values)


def derivative_edges(parts, beta):
    low_total = high_total = 0
    x_low, u_high = Fraction(0), Fraction(1)
    for index in range(1, parts + 1):
        x_high = Fraction(index, parts)
        u_low = u_at(x_high)
        axial_low, axial_high = 1 + beta * u_low, 1 + beta * u_high
        planar_low = 1 + beta * (1 - u_high) / 2
        planar_high = 1 + beta * (1 - u_low) / 2
        mismatch_low = (4 - u_high) * axial_low - (4 + 2 * u_high) * planar_high
        mismatch_high = (4 - u_low) * axial_high - (4 + 2 * u_low) * planar_low
        numerator = _bounds_product((mismatch_low, mismatch_high), (3 * u_low - 1, 3 * u_high - 1))
        p_low, p_high = axial_low * planar_low, axial_high * planar_high
        denominator_low = 4 * p_low * sqrt_edge((1 + u_low) * p_low, False)
        denominator_high = 4 * p_high * sqrt_edge((1 + u_high) * p_high, True)
        inverse = (1 / denominator_high, 1 / denominator_low)
        j = (2 / (1 + x_high**2), 2 / (1 + x_low**2))
        edge = _bounds_product(_bounds_product(numerator, inverse), j)
        low_total += floor_scaled(edge[0])
        high_total += floor_scaled(edge[1]) + 1
        x_low, u_high = x_high, u_low
    return Fraction(low_total, SCALE * parts), Fraction(high_total, SCALE * parts)


class CertifiedDeltaTests(TestCase):
    def test_weight_improvement_is_positive_by_rational_intervals(self):
        low, high = improvement_edges(1024)
        self.assertLess(Fraction(14, 100), low)
        self.assertLess(high, Fraction(17, 100))

    def test_critical_point_lies_between_rational_weights(self):
        _, lower_weight_derivative = derivative_edges(4096, Fraction(3, 4))
        upper_weight_derivative, _ = derivative_edges(1024, Fraction(19, 25))
        self.assertLess(lower_weight_derivative, 0)
        self.assertGreater(upper_weight_derivative, 0)
