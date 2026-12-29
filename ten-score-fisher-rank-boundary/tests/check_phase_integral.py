# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Frame identities and phase-integrated checks for rank-two and rank-three weights."""

from math import pi, sqrt
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.special import ellipe, ellipkm1
from scipy.stats import qmc


def oriented_frames(theta, phi):
    sin_theta, cos_theta = np.sin(theta), np.cos(theta)
    sin_phi, cos_phi = np.sin(phi), np.cos(phi)
    axis = np.stack([sin_theta * cos_phi, sin_theta * sin_phi, cos_theta], axis=-1)
    first = np.stack([cos_theta * cos_phi, cos_theta * sin_phi, -sin_theta], axis=-1)
    second = np.stack([-sin_phi, cos_phi, np.zeros_like(theta)], axis=-1)
    return first, second, axis


def projected_frames(samples, rank):
    phi_left = 2 * pi * samples[:, 1]
    phi_right = 2 * pi * samples[:, 3]
    theta_left = pi * samples[:, 0]
    theta_right = np.arccos(2 * samples[:, 2] - 1)
    left1, left2, left = oriented_frames(theta_left, phi_left)
    right1, right2, right = oriented_frames(theta_right, phi_right)
    axial = left * right
    planar = (left1 * right1 + left2 * right2) / sqrt(2)
    phase = (left1 * right2 - left2 * right1) / sqrt(2)
    if rank == 2:
        for vector in (axial, planar, phase):
            vector[:, 2] = 0
    return left, right, axial, planar, phase


def dot(left, right):
    return np.einsum("ni,ni->n", left, right)


def gram_three(first, second):
    return dot(first, first), dot(first, second), dot(second, second)


def phase_average(samples, rank, ridge):
    """Return the dimensionless integral over uniform phase on each pair of axes."""
    left, right, axial, planar, phase = projected_frames(samples, rank)
    aa = dot(axial, axial)
    b11, b12, b22 = gram_three(planar, phase)
    g11, g12, g22 = gram_three(np.cross(axial, planar), np.cross(axial, phase))
    if rank == 3:
        # Cauchy--Binet in the three-dimensional projection, in a stable form.
        cubic = (np.prod(right, axis=1) - np.prod(left, axis=1)) / 2
        det_gram = aa * cubic**2
    else:
        det_gram = np.zeros_like(aa)

    c11, c22 = aa + b11, aa + b22
    det_matrix = (
        det_gram + ridge * (g11 * c22 + g22 * c11 - 2 * g12 * b12)
        + ridge**2 * (g11 + g22 + c11 * c22 - b12**2)
        + ridge**3 * (c11 + c22) + ridge**4
    )
    d11 = g11 + ridge * c11 + ridge**2
    d12 = g12 + ridge * b12
    d22 = g22 + ridge * c22 + ridge**2
    gap = np.sqrt((d11 - d22)**2 + 4 * d12**2)
    largest = (d11 + d22 + gap) / 2
    complement = np.minimum(det_matrix / largest**2, 1)
    parameter = 1 - complement
    # scipy.ellipkm1 accepts 1-m directly, avoiding cancellation near m=1.
    elliptic_first = ellipkm1(complement)
    elliptic_second = ellipe(parameter)
    difference = np.where(
        parameter > 1e-6,
        2 * (elliptic_second - elliptic_first) / np.maximum(parameter, 1e-100)
        + elliptic_first,
        -pi * parameter / 16 - 3 * pi * parameter**2 / 64,
    )
    b_anisotropy = ((b11 - b22) * (d11 - d22) + 4 * b12 * d12) / (
        2 * np.where(gap > 0, gap, 1)
    )
    u = left[:, 2] ** 2
    axial_weight, planar_weight = 4 - u, 4 + 2 * u
    numerator = (
        (axial_weight * (aa + ridge) + planar_weight * ((b11 + b22) / 2 + ridge))
        * elliptic_first + planar_weight * b_anisotropy * difference
    )
    return (2 / pi) * numerator / np.sqrt((1 + u) * largest)


def angular_integral(power, seed, rank, ridge):
    samples = qmc.Sobol(4, scramble=True, seed=seed).random_base2(power)
    return pi / 2 * np.mean(phase_average(samples, rank, ridge))


class BoundaryPhaseTests(unittest.TestCase):
    def test_projected_frame_identities(self):
        samples = np.random.default_rng(442).uniform(size=(84, 4))
        a, b, e, v, w = projected_frames(samples, 3)
        det = dot(e, np.cross(v, w))
        np.testing.assert_allclose(det, (np.prod(b, axis=1) - np.prod(a, axis=1)) / 2,
                                   rtol=0, atol=1e-15)
        c, d = np.cross(e, v), np.cross(e, w)
        trace = np.sum(c**2 + d**2, axis=1)
        expected = np.sum(e**2 * (a**2 + b**2), axis=1) / 2 - 3 * np.prod(e, axis=1)
        np.testing.assert_allclose(trace, expected, rtol=0, atol=1e-15)
        np.testing.assert_allclose(dot(np.cross(c, d), np.cross(c, d)), dot(e, e) * det**2,
                                   rtol=0, atol=1e-15)

    def test_elliptic_average_matches_direct_phase_quadrature(self):
        samples = np.random.default_rng(228).uniform(size=(6, 4))
        for rank, ridge in ((3, 0), (3, 0.013), (2, 0.004)):
            left, _, e, v, w = projected_frames(samples, rank)
            direct = []
            for a, ee, vv, ww in zip(left, e, v, w):
                u = a[2] ** 2
                aa = ee @ ee + ridge
                def integrand(phi):
                    soft = vv * np.cos(phi) + ww * np.sin(phi)
                    bb = soft @ soft + ridge
                    h = ee @ soft
                    return ((4 + 2 * u) * bb + (4 - u) * aa) / sqrt((1 + u) * (aa * bb - h*h))
                direct.append(quad(integrand, 0, pi, epsabs=1e-10, epsrel=1e-10, limit=160)[0] / pi)
            np.testing.assert_allclose(phase_average(samples, rank, ridge), direct,
                                       rtol=2e-10, atol=1e-10)

    def test_rank_two_polar_seed_has_simple_root_and_nonzero_planar_numerator(self):
        samples = np.array([[0, 0, 3 / 4, 1 / 8]])
        _, b, _, v, w = projected_frames(samples, 2)
        root = np.arctan(2)
        projected_v = v[0] * np.cos(root) + w[0] * np.sin(root)
        projected_derivative = -v[0] * np.sin(root) + w[0] * np.cos(root)
        axial_direction = np.array([b[0, 0], 0, 0])
        np.testing.assert_allclose(projected_v, [-3 / (4 * sqrt(5)), 0, 0], atol=1e-15)
        self.assertGreater(abs(np.cross(axial_direction, projected_derivative)[2]), 0.1)

    def test_ridge_sequence_distinguishes_finite_and_diverging_examples(self):
        estimates = [
            angular_integral(12, 0, rank, ridge)
            for rank, ridge in ((3, 0), (3, 1e-4), (2, 1e-2), (2, 1e-4), (2, 1e-6))
        ]
        self.assertTrue(17.5 < estimates[0] < 18.5, estimates)
        self.assertTrue(17 < estimates[1] < 18, estimates)
        self.assertTrue(21 < estimates[2] < 25, estimates)
        self.assertTrue(52 < estimates[3] < 64, estimates)
        self.assertTrue(98 < estimates[4] < 122, estimates)


def report(power):
    examples = [
        (3, 0), (3, 1e-6), (3, 1e-4), (3, 1e-2),
        (2, 1e-2), (2, 1e-4), (2, 1e-6),
    ]
    prefactor = 3 / (32 * sqrt(2 * pi))
    print("rank  ridge    angular mean   scramble SD  coefficient without invariant term")
    for rank, ridge in examples:
        values = [angular_integral(power, seed, rank, ridge) for seed in range(4)]
        mean, spread = np.mean(values), np.std(values, ddof=1)
        print(f"{rank:>4}  {ridge:>6g}  {mean:>12.7f}  {spread:>11.7f}  {prefactor * mean:>15.7f}")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--power", default=17, type=int, help="Sobol sample exponent")
    report(parser.parse_args().power)
