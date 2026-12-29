#!/usr/bin/env python3
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Deterministic local checks for a bidiagonal family of Fisher compressions."""

import argparse
import unittest

import numpy as np


def quadratures(d, i, j):
    """Return Hermitian quadratures of unit norm for the trace/d metric."""
    real = np.zeros((d, d), dtype=complex)
    imag = np.zeros_like(real)
    real[i, j] = real[j, i] = np.sqrt(d / 2)
    imag[i, j] = -1j * np.sqrt(d / 2)
    imag[j, i] = imag[i, j].conjugate()
    return real, imag


def ambient_basis(d):
    basis = []
    for i in range(d):
        for j in range(i + 1, d):
            basis.extend(quadratures(d, i, j))
    for k in range(1, d):
        diagonal = np.r_[np.ones(k), -k, np.zeros(d - k - 1)]
        basis.append(np.diag(diagonal) * np.sqrt(d / (k * (k + 1))))
    return np.array(basis)


def inner(left, right):
    """Pair two batches of Hermitian matrices by tr(AB)/d."""
    return np.einsum("aij,bji->ab", left, right).real / left.shape[-1]


def skew(draw, basis):
    """Gaussian skew evaluated at the specified traceless Hermitian draw."""
    commutator = -1j * (draw @ basis - basis @ draw)
    return inner(commutator, basis)


def setup(p):
    d = 2 * p
    diag_scores = []
    a_real, a_imag, b_real, b_imag = [], [], [], []
    for i in range(p):
        a_id = i + 1
        diag = np.zeros(d)
        diag[a_id] = 1
        x, y = quadratures(d, 0, a_id)
        a_real.append(x)
        a_imag.append(y)
        if i < p - 1:
            b_id = p + i + 1
            diag[b_id] = 1
            x, y = quadratures(d, 0, b_id)
            b_real.append(x)
            b_imag.append(y)
        diag_scores.append(np.diag(diag - diag.mean()))
    q_scores = [a_real[0], *[a_real[i + 1] + b_real[i] for i in range(p - 1)]]
    raw = np.array(diag_scores + q_scores, dtype=complex)
    ambient = ambient_basis(d)
    coords = inner(raw, ambient).T
    gram = inner(raw, raw)
    values, vectors = np.linalg.eigh(gram)
    inverse_sqrt = (vectors / np.sqrt(values)) @ vectors.T
    orthogonal, _ = np.linalg.qr(coords, mode="complete")
    scored = np.einsum("ab,bij->aij", inverse_sqrt, raw)
    omitted = np.einsum("ba,bij->aij", orthogonal[:, 2 * p :], ambient)
    return raw, scored, omitted, inverse_sqrt, np.array(a_imag), np.array(b_imag), a_real[-1]


def draw_for(a, b, a_imag, b_imag, endpoint):
    """Set the diagonal and superdiagonal of the raw scored block to a and b."""
    draw = endpoint - np.einsum("a,aij->ij", a, a_imag)
    if len(b):
        draw -= np.einsum("a,aij->ij", b, b_imag)
    return draw


def half_nuclear(matrix):
    return np.sum(np.linalg.svd(matrix, compute_uv=False)) / 2


class BidiagonalFisherChecks(unittest.TestCase):
    def test_exact_bidiagonal_and_pfaffian_product(self):
        # Use unweighted raw scores here to verify the exact structural zeros.
        for p in (1, 2, 3, 4, 5):
            raw, scored, omitted, normalizer, a_imag, b_imag, endpoint = setup(p)
            a = np.linspace(0.25, 0.75, p)
            b = np.linspace(-0.8, -0.4, p - 1)
            draw = draw_for(a, b, a_imag, b_imag, endpoint)
            expected_a = np.diag(a)
            if p > 1:
                expected_a += np.diag(b, 1)
            actual = skew(draw, raw)
            np.testing.assert_allclose(actual[:p, p:], expected_a, atol=2e-14)
            np.testing.assert_allclose(actual[:p, :p], 0, atol=2e-14)
            # The lower block may be populated by other draws; this slice fixes it to zero.
            np.testing.assert_allclose(actual[p:, p:], 0, atol=2e-14)
            np.testing.assert_allclose(np.sqrt(np.linalg.det(actual)), abs(np.prod(a)))
            full = np.concatenate((scored, omitted))
            np.testing.assert_allclose(inner(full, full), np.eye(len(full)), atol=3e-14)
            transformed = skew(draw, scored)
            np.testing.assert_allclose(transformed, normalizer @ actual @ normalizer, atol=2e-14)

    def test_rank_two_loss_and_omitted_coupling(self):
        rng = np.random.default_rng(824)
        for p in (1, 2, 3, 4, 5):
            raw, scored, omitted, normalizer, a_imag, b_imag, endpoint = setup(p)
            # A nonzero leaf-to-leaf commutator changes the lower diagonal block C.
            leaf_term = quadratures(2 * p, 1, 2)[1] if p > 1 else 0
            draw = draw_for(np.zeros(p), np.ones(p - 1), a_imag, b_imag, endpoint)
            draw += leaf_term
            scored_dim = len(scored)
            skew_full = skew(draw, np.concatenate((scored, omitted)))
            k = skew_full[:scored_dim, :scored_dim]
            l = skew_full[:scored_dim, scored_dim:]
            if p > 1:
                self.assertGreater(np.linalg.norm(skew(draw, raw)[p:, p:]), 0.5)
            q, _ = np.linalg.qr(rng.normal(size=k.shape))
            weight_root = (q * np.linspace(0.7, 1.8, len(k))) @ q.T
            weighted_k = weight_root @ k @ weight_root
            weighted_l = weight_root @ l
            u, s, _ = np.linalg.svd(weighted_k)
            self.assertEqual(np.count_nonzero(s > 1e-12), 2 * p - 2)
            self.assertGreater(np.linalg.norm(u[:, -2:].T @ weighted_l, 2), 0.1)
            np.testing.assert_allclose(skew(draw, np.array([raw[p - 1], a_imag[-1]]))[0, 1], 1)
            np.testing.assert_allclose(inner(scored, a_imag[-1:]), 0, atol=2e-14)

    def test_soft_frequency_has_product_scale(self):
        for p in (1, 2, 3, 4, 5):
            _, scored, _, _, a_imag, b_imag, endpoint = setup(p)
            ratios = []
            for t in (0.025, 0.0125, 0.00625):
                draw = draw_for(np.full(p, t), np.ones(p - 1), a_imag, b_imag, endpoint)
                singular = np.linalg.svd(skew(draw, scored), compute_uv=False)
                ratios.append(singular[-1] / t**p)
            d = 2 * p
            predicted = d / np.sqrt(d - 1)
            np.testing.assert_allclose(ratios, predicted, rtol=0.03)



def qutrit_coefficient(order):
    """Integrate the two beta factors after the angle substitutions."""
    nodes, weights = np.polynomial.legendre.leggauss(order)
    angles = (nodes + 1.0) * np.pi / 4.0
    angle_weights = weights * np.pi / 4.0
    u = np.sin(angles[:, None]) ** 2
    v = np.sin(angles[None, :]) ** 2
    beta_u_weights = angle_weights * 2.0 / np.pi
    beta_v_weights = angle_weights * 3.0 * np.cos(angles) ** 2 * np.sin(angles)
    mean = beta_u_weights @ np.sqrt(v**2 * u * (1.0 - u) + v * (1.0 - v)) @ beta_v_weights
    return 5.0 / (4.0 * np.pi**1.5) * (1.0 + np.sqrt(3.0) * mean)


class QutritCoefficientCheck(unittest.TestCase):
    def test_beta_quadrature(self):
        coarse = qutrit_coefficient(80)
        fine = qutrit_coefficient(160)
        self.assertAlmostEqual(coarse, fine, places=10)
        self.assertAlmostEqual(fine, 0.39217215080532, places=10)


def print_example():
    p, rho = 3, 1e-7
    _, scored, omitted, _, a_imag, b_imag, endpoint = setup(p)
    full = np.concatenate((scored, omitted))
    weighting = np.r_[np.ones(2 * p), np.full(len(omitted), np.sqrt(rho))]
    print(f"Six-level model, three small coordinates equal to t, omitted weight {rho:g}")
    print("         t   smallest frequency   frequency/t^3      support increment")
    for t in (0.2, 0.1, 0.05, 0.025, 0.0125):
        draw = draw_for(np.full(p, t), np.ones(p - 1), a_imag, b_imag, endpoint)
        g = skew(draw, full)
        k = g[: 2 * p, : 2 * p]
        smallest = np.linalg.svd(k, compute_uv=False)[-1]
        delta = half_nuclear(weighting[:, None] * g * weighting) - half_nuclear(k)
        print(f"{t:10.6f} {smallest:20.10g} {smallest / t**3:15.8f} {delta:22.10g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--examples", action="store_true")
    options = parser.parse_args()
    if options.examples:
        print_example()
        print(f"Qutrit squared-logarithm coefficient: {qutrit_coefficient(160):.11f}")
    else:
        unittest.main(argv=[__file__], verbosity=2)
