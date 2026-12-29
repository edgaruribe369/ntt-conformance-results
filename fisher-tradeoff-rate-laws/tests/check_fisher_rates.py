#!/usr/bin/env python3
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Independent checks for dense commuting-half Fisher compressions."""

import argparse
from math import erf, expm1, sqrt
import unittest

import numpy as np


def quadratures(d, i, j):
    """Orthonormal real and imaginary Hermitian scores on levels i, j."""
    real = np.zeros((d, d), dtype=complex)
    imag = np.zeros_like(real)
    amplitude = sqrt(d / 2)
    real[i, j] = real[j, i] = amplitude
    imag[i, j] = -1j * amplitude
    imag[j, i] = imag[i, j].conjugate()
    return real, imag


def inner(left, right):
    return np.einsum("aij,bji->ab", left, right).real / left.shape[-1]


def skew(draw, scores):
    return inner(-1j * (draw @ scores - scores @ draw), scores)


def build_scores(p):
    """Construct p centered leaf indicators and p summed hub quadratures."""
    d = 2 * p
    flags = []
    for label in range(p, d):
        diagonal = np.full(d, -1.0 / d)
        diagonal[label] += 1.0
        flags.append(np.diag(diagonal))
    roots = np.array(
        [[quadratures(d, hub, p + leaf) for hub in range(p)] for leaf in range(p)]
    )
    real = roots[:, :, 0]
    imag = roots[:, :, 1]
    raw = np.concatenate((np.array(flags, dtype=complex), real.sum(axis=0)))
    gram = inner(raw, raw)
    values, vectors = np.linalg.eigh(gram)
    inverse_root = (vectors / np.sqrt(values)) @ vectors.T
    orthonormal = np.einsum("ab,bij->aij", inverse_root, raw)
    return raw, orthonormal, real, imag


def gaussian_draw(d, rng):
    entries = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
    draw = (entries + entries.conj().T) / 2
    return draw - np.trace(draw) * np.eye(d) / d


def positive_frequencies(k):
    return np.linalg.svd(k, compute_uv=False)[::2]


def dense_small_ball_quadrature(t, order=192):
    """Integrate erf(t/(sqrt(2)r)) against the chi-two density."""
    nodes, weights = np.polynomial.legendre.leggauss(order)
    radius = np.exp(27 * (nodes + 1) - 50)
    conditional = np.array([erf(t / (sqrt(2) * x)) for x in radius])
    return 27 * (weights @ (conditional * radius**2 * np.exp(-radius**2 / 2)))


def product_small_ball_quadrature(t, order=192):
    """Integrate the small-ball law for two independent standard Gaussians."""
    nodes, weights = np.polynomial.legendre.leggauss(order)
    radius = np.exp(27 * (nodes + 1) - 50)
    conditional = np.array([erf(t / (sqrt(2) * x)) for x in radius])
    return 27 * sqrt(2 / np.pi) * (weights @ (conditional * radius * np.exp(-radius**2 / 2)))


def qutrit_scores():
    d = 3
    diagonals = np.array([np.diag([1, -1, 0]) * sqrt(1.5),
                          np.diag([1, 1, -2]) / sqrt(2)])
    x01, y01 = quadratures(d, 0, 1)
    x12, y12 = quadratures(d, 1, 2)
    scored = np.concatenate((diagonals, [(x01 + x12) / sqrt(2),
                                        (y01 + y12) / sqrt(2)]))
    return scored, np.array([x01, x12]), np.array([y01, y12])


def abstract_harmonic_chain(x, y, link=1.0):
    diagonal = [x, x - sqrt(3) * y, x + sqrt(3) * y]
    b = np.diag(diagonal) + np.diag([link, link], 1)
    zero = np.zeros((3, 3))
    return np.block([[zero, b], [-b.T, zero]])


def harmonic_chain_slice(t):
    k = abstract_harmonic_chain(t, 0)
    cross = np.zeros((6, 1))
    cross[2, 0] = t**3
    weighted = np.block([[k, cross], [-cross.T, np.zeros((1, 1))]])
    soft = positive_frequencies(k)[-1]
    increment = positive_frequencies(weighted).sum() - positive_frequencies(k).sum()
    return soft / t**3, increment / t**3


class DenseCommutingHalfChecks(unittest.TestCase):
    def test_exact_blocks_and_pfaffian_magnitude(self):
        rng = np.random.default_rng(812)
        for p in (2, 3, 4):
            raw, orthonormal, _, imag = build_scores(p)
            d = 2 * p
            np.testing.assert_allclose(inner(orthonormal, orthonormal), np.eye(d), atol=2e-14)
            for _ in range(4):
                draw = gaussian_draw(d, rng)
                internal = skew(draw, raw)
                b = -inner(draw[None, :, :], imag.reshape(p * p, d, d)).reshape(p, p)
                c = np.zeros((p, p))
                for j in range(p):
                    for l in range(j + 1, p):
                        _, chord = quadratures(d, j, l)
                        c[j, l] = p * sqrt(d / 2) * inner(draw[None], chord[None])[0, 0]
                c -= c.T
                expected = np.block([[np.zeros((p, p)), b], [-b.T, c]])
                np.testing.assert_allclose(internal, expected, atol=3e-14, rtol=1e-13)
                expected_pf = abs(np.linalg.det(b))
                np.testing.assert_allclose(np.prod(positive_frequencies(internal)), expected_pf,
                                           atol=3e-13, rtol=1e-11)

    def test_regular_rank_loss_and_omitted_coupling(self):
        for p in (2, 3, 4):
            raw, orthonormal, real, imag = build_scores(p)
            draw_at_wall = real[0, 0] - sum(imag[j, j] for j in range(1, p))
            omitted = imag[0, 0]
            np.testing.assert_allclose(inner(orthonormal, omitted[None]), 0, atol=2e-14)
            combined = np.concatenate((orthonormal, omitted[None]))
            g = skew(draw_at_wall, combined)
            k = g[:-1, :-1]
            l = g[:-1, -1]
            null, singular, _ = np.linalg.svd(k)
            self.assertEqual(np.count_nonzero(singular > 1e-13), 2 * p - 2)
            self.assertGreater(np.linalg.norm(null[:, -2:].T @ l), 1)
            cross_bracket = skew(draw_at_wall, np.stack((raw[0], omitted)))[0, 1]
            self.assertAlmostEqual(cross_bracket, 1.0)
            for t in (-0.1, 0.1):
                b = skew(draw_at_wall - t * omitted, raw)[:p, p:]
                self.assertAlmostEqual(np.linalg.det(b), t)

    def test_dense_four_level_slice(self):
        _, scored, real, imag = build_scores(2)
        t = 1e-4
        draw = real[0, 0] - t * imag[0, 0] - imag[1, 1]
        hard, soft = positive_frequencies(skew(draw, scored))
        self.assertAlmostEqual(hard, sqrt(3), places=7)
        self.assertAlmostEqual(soft / t, 2 * sqrt(2 / 3), places=7)

    def test_dense_two_by_two_determinant_small_ball(self):
        for t in (1e-4, 0.001, 0.01, 0.1, 0.5, 1.0):
            self.assertAlmostEqual(dense_small_ball_quadrature(t), -expm1(-t), places=9)


    def test_qutrit_dense_determinant_and_omitted_coupling(self):
        scored, real, imag = qutrit_scores()
        np.testing.assert_allclose(inner(scored, scored), np.eye(4), atol=2e-15)
        gradients = np.column_stack((scored[:2, 0, 0] - scored[:2, 1, 1],
                                     scored[:2, 1, 1] - scored[:2, 2, 2])).real
        z = np.array([[0.25, -0.8], [0.45, 1.7]])
        draw = np.einsum("a,aij->ij", z[:, 0], imag) - np.einsum("a,aij->ij", z[:, 1], real)
        block = skew(draw, scored)
        np.testing.assert_allclose(block[:2, 2:], gradients @ z / sqrt(2), atol=2e-15)
        self.assertAlmostEqual(np.prod(positive_frequencies(block)),
                               3 * sqrt(3) / 2 * abs(np.linalg.det(z)))
        x02, y02 = quadratures(3, 0, 2)
        draw_at_wall = -real[-1] + x02
        joint = np.concatenate((scored, y02[None]))
        g = skew(draw_at_wall, joint)
        null, singular, _ = np.linalg.svd(g[:4, :4])
        self.assertEqual(np.count_nonzero(singular > 1e-13), 2)
        self.assertGreater(np.linalg.norm(null[:, -2:].T @ g[:4, 4]), 1)

    def test_abstract_harmonic_chain_violates_jacobi_contraction(self):
        coefficients = [abstract_harmonic_chain(1, 0, 0),
                        abstract_harmonic_chain(0, 1, 0),
                        abstract_harmonic_chain(0, 0, 1)]
        j = sum(a[0, 1] * a[3, 4] - a[0, 3] * a[1, 4] + a[0, 4] * a[1, 3]
                for a in coefficients)
        self.assertAlmostEqual(j, -1.0)

    def test_abstract_harmonic_chain_soft_scale(self):
        x, y = 0.19, -0.34
        self.assertAlmostEqual(np.prod(positive_frequencies(abstract_harmonic_chain(x, y))),
                               abs(x**3 - 3 * x * y**2))
        for t in (0.025, 0.0125, 0.00625):
            soft_slope, increment_slope = harmonic_chain_slice(t)
            self.assertLess(abs(soft_slope - 1), 1.1 * t**2)
            self.assertLess(abs(increment_slope - (sqrt(2) - 1)), 0.2 * t**2)


def print_examples():
    _, scored, real, imag = build_scores(2)
    print("Dense four-level model, B=diag(t,1)")
    print("t             hard frequency    soft frequency/t")
    for t in (0.1, 0.025, 0.00625, 0.0015625):
        draw = real[0, 0] - t * imag[0, 0] - imag[1, 1]
        hard, soft = positive_frequencies(skew(draw, scored))
        print(f"{t:10.7f}    {hard:13.9f}       {soft/t:13.9f}")
    print(f"limiting hard frequency and soft slope: {sqrt(3):.9f}, {2*sqrt(2/3):.9f}")
    print("\nGaussian determinant and independent-product small-ball probabilities")
    print("u             dense determinant    diagonal product")
    for u in (0.1, 0.01, 0.001, 0.0001):
        print(f"{u:8.4g}      {-expm1(-u):.10f}       {product_small_ball_quadrature(u):.10f}")

    print("\nAbstract cubic harmonic chain, y=0, rho=t^6")
    print("t             soft frequency/t^3    support increment/t^3")
    for t in (0.1, 0.05, 0.025, 0.0125):
        soft_slope, increment_slope = harmonic_chain_slice(t)
        print(f"{t:8.4g}      {soft_slope:.10f}             {increment_slope:.10f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--examples", action="store_true")
    if parser.parse_args().examples:
        print_examples()
    else:
        unittest.main(argv=[__file__], verbosity=2)
