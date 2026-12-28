"""Model checks for the collective Fisher deficit region and score reflection."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import argparse
from math import comb, sqrt
import unittest

import numpy as np


def sphere_rule(polar_order, azimuth_count):
    """Return product Gauss--Legendre and equally spaced azimuth directions."""
    z, weights = np.polynomial.legendre.leggauss(polar_order)
    azimuth = 2 * np.pi * np.arange(azimuth_count) / azimuth_count
    radius = np.sqrt(1 - z * z)
    directions = np.stack(np.broadcast_arrays(
        radius[:, None] * np.cos(azimuth),
        radius[:, None] * np.sin(azimuth),
        z[:, None]), axis=-1)
    return directions.reshape(-1, 3), np.repeat(weights / (2 * azimuth_count), azimuth_count)


def spin_operators(two_j):
    ladder = np.sqrt(np.arange(two_j, 0, -1) * np.arange(1, two_j + 1))
    raise_op = np.diag(ladder, -1)
    return np.array([(raise_op + raise_op.T) / 2,
                     (raise_op - raise_op.T) / (2j),
                     np.diag(np.arange(two_j + 1) - two_j / 2)])


def coherent_cubature(two_j):
    """Rows of coherent unit rays, with probabilities resolving I/(2j+1)."""
    directions, probabilities = sphere_rule(max(2, (two_j + 2) // 2),
                                             max(3, two_j + 1))
    r = np.arange(two_j + 1)
    p = (1 + directions[:, 2:3]) / 2
    binomial = np.array([comb(two_j, int(k)) for k in r], dtype=float)
    amplitudes = np.sqrt(binomial * p ** r * (1 - p) ** (two_j - r))
    phase = np.arctan2(directions[:, 1], directions[:, 0])
    rays = amplitudes * np.exp(-1j * phase[:, None] * r)
    return rays, probabilities, directions


def aligned_conjugation(rays, operators, axis):
    """Rotate conjugation in the J_z eigenbasis to reflect the selected axis."""
    y = np.array([0., 1., 0.])
    rotation_axis = np.cross(y, axis)
    rotation_sine = np.linalg.norm(rotation_axis)
    cosine = np.dot(y, axis)
    if rotation_sine < 1e-14:
        if cosine > 0:
            return rays.conjugate()
        rotation_axis = np.array([1., 0., 0.])
    else:
        rotation_axis /= rotation_sine
    angle = np.arctan2(rotation_sine, cosine)
    generator = np.einsum("i,iab->ab", rotation_axis, operators)
    eigenvalues, basis = np.linalg.eigh(generator)
    unitary = (basis * np.exp(-1j * angle * eigenvalues)) @ basis.conjugate().T
    columns = rays.T
    return (unitary @ (unitary.conjugate().T @ columns).conjugate()).T


def spin_scores(rays, operators):
    return np.einsum("na,iab,nb->ni", rays.conjugate(), operators, rays,
                     optimize=True).real


def deficit(two_j, scores, probabilities):
    """Spin deficit divided by j, in unscaled angular momentum coordinates."""
    j = two_j / 2
    return (j + 1) * np.eye(3) / 3 - (scores.T * probabilities) @ scores / j


def support_and_gradient(weight, polar_order=96, azimuth_count=256):
    """Evaluate C(W) and its gradient for positive definite W by quadrature."""
    directions, probabilities = sphere_rule(polar_order, azimuth_count)
    inverse = np.linalg.inv(weight)
    project = directions @ inverse
    inner = np.einsum("na,na->n", project, directions)
    profile = np.sqrt(np.linalg.det(weight) * inner)
    area = probabilities * profile
    correction = (project.T * (area / inner)) @ project
    return float(area.sum()), 0.5 * (area.sum() * inverse - correction)


class RegionChecks(unittest.TestCase):
    def test_dense_coherent_cubature_and_reflection(self):
        axis = np.array([2., -1., 3.]) / sqrt(14)
        projection = np.eye(3) - np.outer(axis, axis)
        for two_j in (1, 2, 7, 16, 31):
            operators = spin_operators(two_j)
            rays, probabilities, directions = coherent_cubature(two_j)
            density = (rays.T * probabilities) @ rays.conjugate()
            np.testing.assert_allclose(density, np.eye(two_j + 1) / (two_j + 1), atol=3e-15)
            j = two_j / 2
            scores = spin_scores(rays, operators)
            np.testing.assert_allclose(scores, j * directions, atol=2e-13)
            reflected_rays = aligned_conjugation(rays, operators, axis)
            reflected_scores = spin_scores(reflected_rays, operators)
            paired = (scores + reflected_scores) / 2
            np.testing.assert_allclose(paired, scores @ projection, atol=2e-13)
            density = (reflected_rays.T * probabilities) @ reflected_rays.conjugate()
            np.testing.assert_allclose(density, np.eye(two_j + 1) / (two_j + 1), atol=3e-15)
            base = deficit(two_j, scores, probabilities)
            np.testing.assert_allclose(base, np.eye(3) / 3, atol=5e-14)
            branch = deficit(two_j, paired, probabilities)
            increment = j / 3 * np.outer(axis, axis)
            np.testing.assert_allclose(branch - base, increment, atol=5e-14)
            target = 0.15
            mix = 3 * target / j
            combined = deficit(two_j, np.vstack([scores, paired]),
                               np.r_[probabilities * (1 - mix), probabilities * mix])
            np.testing.assert_allclose(combined, base + target*np.outer(axis, axis), atol=5e-14)

    def test_exact_general_base_increment_correction(self):
        two_j = 12
        j = two_j / 2
        dim = two_j + 1
        rng = np.random.default_rng(613413)
        raw = rng.normal(size=(dim, dim)) + 1j * rng.normal(size=(dim, dim))
        basis, _ = np.linalg.qr(raw)
        operators = spin_operators(two_j)
        rays = basis.T
        probabilities = np.full(dim, 1 / dim)
        scores = spin_scores(rays, operators)
        base = deficit(two_j, scores, probabilities)
        eigenvalues = np.array([0.03, 0.07, 0.2])
        target_basis, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        mixed_scores = [scores]
        mixed_probabilities = [probabilities * (1 - 3 * eigenvalues.sum() / (j + 1))]
        target = (target_basis * eigenvalues) @ target_basis.T
        correction = np.zeros((3, 3))
        for added, axis in zip(eigenvalues, target_basis.T):
            reflected = aligned_conjugation(rays, operators, axis)
            paired = (scores + spin_scores(reflected, operators)) / 2
            projection = np.eye(3) - np.outer(axis, axis)
            phase_probability = 3 * added / (j + 1)
            correction += phase_probability * (projection @ base @ projection - base)
            mixed_scores.append(paired)
            mixed_probabilities.append(probabilities * phase_probability)
        mixed = deficit(two_j, np.vstack(mixed_scores), np.concatenate(mixed_probabilities))
        np.testing.assert_allclose(mixed - base, target + correction, atol=2e-14)

    def test_sphere_gradient_and_support(self):
        w = np.diag([1., 1., 4.])
        cost, gradient = support_and_gradient(w)
        pi_root = np.pi / sqrt(3)
        axial = np.array([1 / 12 + 2 * pi_root / 9,
                          1 / 12 + 2 * pi_root / 9,
                          1 / 12 + pi_root / 18])
        np.testing.assert_allclose(gradient, np.diag(axial), atol=3e-14)
        self.assertAlmostEqual(cost, 0.5 + 2 * pi_root / 3, places=13)

        w = np.array([[2., 0.3, -0.4], [0.3, 6., 0.1], [-0.4, 0.1, 0.5]])
        direction = np.array([[0.1, 0.3, -0.6], [0.3, 0.1, 0.], [-0.6, 0., 0.2]])
        cost, gradient = support_and_gradient(w)
        self.assertAlmostEqual(np.trace(w @ gradient), cost, places=13)
        step = 1e-5
        forward, _ = support_and_gradient(w + step * direction)
        backward, _ = support_and_gradient(w - step * direction)
        self.assertAlmostEqual((forward - backward) / (2 * step),
                               np.trace(direction @ gradient), places=9)
        rng = np.random.default_rng(2190)
        for _ in range(12):
            matrix = rng.normal(size=(3, 3))
            comparison = matrix @ matrix.T + 0.5 * np.eye(3)
            target_cost, _ = support_and_gradient(comparison)
            self.assertGreaterEqual(np.trace(comparison @ gradient), target_cost - 1e-12)


    def test_rank_two_singular_support_slope(self):
        a, b = 1.4, 3.2
        product_root = sqrt(a * b)
        azimuth = 2 * np.pi * np.arange(256) / 256
        transverse = a * np.sin(azimuth)**2 + b * np.cos(azimuth)**2
        predicted = (a + b) / (8 * product_root)
        ratios = []
        for t in (1e-3, 1e-7, 1e-12):
            # Integrate the polar coordinate exactly so the logarithmic
            # behavior is resolved even when the equatorial layer is narrow.
            c = t * transverse
            radical = np.sqrt(a * b - c)
            normalized_difference = np.mean(
                transverse * np.arcsinh(radical / np.sqrt(c)) / (2 * radical))
            ratios.append(normalized_difference / np.log(1 / t))
        self.assertLess(abs(ratios[-1] - predicted), 0.02)
        self.assertLess(abs(ratios[-1] - predicted), abs(ratios[0] - predicted))


def print_examples():
    for weight in (np.diag([1., 1., 4.]), np.diag([0.5, 2., 9.])):
        cost, gradient = support_and_gradient(weight)
        print(f"weight diagonal={weight.diagonal()}, C(W)={cost:.10f}, "
              f"efficient deficit diagonal={gradient.diagonal()}")
    two_j = 16
    j = two_j / 2
    rays, probabilities, _ = coherent_cubature(two_j)
    operators = spin_operators(two_j)
    axis = np.array([1., 0., 1.]) / sqrt(2)
    amount = 0.25
    fraction = 3 * amount / j
    scores = spin_scores(rays, operators)
    paired = (scores + spin_scores(aligned_conjugation(rays, operators, axis), operators)) / 2
    actual = deficit(two_j, np.vstack([scores, paired]),
                     np.r_[probabilities * (1 - fraction), probabilities * fraction])
    print(f"spin={j:g}, branch probability={fraction:.6f}, "
          f"coherent outcomes={len(rays)}")
    print("normalized deficit matrix with controlled rank-one addition")
    print(actual.round(10))
    print("maximum absolute error against I/3 + amount u u^T:",
          np.max(np.abs(actual - np.eye(3)/3 - amount*np.outer(axis, axis))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--examples", action="store_true")
    args, extra = parser.parse_known_args()
    if args.examples:
        print_examples()
    else:
        unittest.main(argv=[__file__, *extra])
