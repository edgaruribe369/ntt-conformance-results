# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Elliptic phase evaluation for the shared-left rank-two Fisher weight."""

from math import exp, pi, sqrt
from unittest import TestCase

import numpy as np
from scipy.special import ellipe, ellipkm1
from numpy.polynomial.legendre import leggauss


def phase_mean(t, s, squared_height, ridge):
    """Return the phase average of the marked trace integrand."""
    u = t * t
    squared_radius = 1 - squared_height
    axial = u * squared_radius
    planar_zero = s * s * squared_height / 2
    planar_sine = s * s * squared_radius / 2
    constant = ridge * (axial + planar_zero + ridge)
    sine = u * planar_sine + ridge * planar_sine
    total = constant + sine
    complement = constant / total
    modulus = sine / total

    phase_constant = ellipkm1(complement) / np.sqrt(total)
    phase_sine = np.divide(
        ellipe(modulus) - complement * ellipkm1(complement), modulus,
        out=np.zeros_like(modulus), where=modulus >= 1e-7,
    )
    phase_sine = np.where(
        modulus < 1e-7, pi / 4 * (1 + modulus / 8), phase_sine
    ) / np.sqrt(total)

    weighted_e = (4 + 2 * u) / np.sqrt(1 + u)
    weighted_v = (4 - u) / np.sqrt(1 + u)
    constant_numerator = (
        weighted_e * (planar_zero + ridge) + weighted_v * (axial + ridge)
    )
    return (2 / pi) * (
        constant_numerator * phase_constant + weighted_e * planar_sine * phase_sine
    )


def angular_trace(log_size, order):
    """Integrate axes with logarithmic panels near both angular endpoints."""
    nodes, weights = leggauss(order)
    height_angle = (nodes + 1) * pi / 4
    squared_height = np.sin(height_angle)[None, :] ** 2
    height_weights = weights * (pi / 4) * np.cos(height_angle)
    ridge = exp(-log_size)
    panels = np.linspace(0, log_size / 2 + 32, int(log_size / 4) + 17)
    result = 0.0
    for lo, hi in zip(panels[:-1], panels[1:]):
        distance = (pi / 4) * np.exp(-(lo + hi) / 2 - (hi - lo) / 2 * nodes)
        t = np.cos(distance)[:, None]
        s = np.sin(distance)[:, None]
        combined = phase_mean(t, s, squared_height, ridge)
        combined += phase_mean(s, t, squared_height, ridge)
        result += (hi - lo) / 2 * ((weights * distance) @ combined @ height_weights)
    return result


class RankTwoPhaseTests(TestCase):
    def test_phase_method_agrees_with_direct_integration(self):
        t, s = np.cos(0.42), np.sin(0.42)
        squared_height = 0.36
        ridge = 0.01
        nodes, weights = leggauss(80)
        u = t * t
        sine = np.sin((nodes + 1) * pi / 4) ** 2
        a = u * (1 - squared_height)
        b = s * s / 2 * (squared_height + (1 - squared_height) * sine)
        determinant = u * s * s / 2 * (1 - squared_height) * sine + ridge * (a + b + ridge)
        integrand = ((4 - u) * (a + ridge) + (4 + 2 * u) * (b + ridge))
        expected = (weights @ (integrand / np.sqrt((1 + u) * determinant))) / 2
        self.assertAlmostEqual(phase_mean(t, s, squared_height, ridge), expected, places=12)

    def test_log_squared_coefficient(self):
        predicted = (3 + 2 * sqrt(2)) / 16
        order = 36
        early = angular_trace(80, order) / 80**2
        late = angular_trace(480, order) / 480**2
        repeated = angular_trace(480, order + 12) / 480**2
        self.assertAlmostEqual(late, repeated, places=5)
        self.assertLess(abs(late - predicted), abs(early - predicted))
        self.assertAlmostEqual(late, predicted, delta=0.005)


if __name__ == "__main__":
    for size in (40, 80, 240, 480):
        result = angular_trace(size, 48)
        print(f"log inverse ridge={size}: angular trace / log^2={result / size**2:.10f}")
    print(f"predicted coefficient={(3 + 2 * sqrt(2)) / 16:.10f}")
