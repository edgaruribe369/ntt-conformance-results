"""Numerical checks for singular weighted Gaussian covariance faces."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import argparse
from math import pi, sqrt
import unittest

import numpy as np


J = np.array([[0., 1.], [-1., 0.]])


def absolute_skew(skew):
    values, vectors = np.linalg.eigh(1j * skew)
    return ((vectors * np.abs(values)) @ vectors.conj().T).real


def skew_with_rank(size, pair_count, rng):
    canonical = np.zeros((size, size))
    for pair in range(pair_count):
        start = 2 * pair
        canonical[start:start + 2, start:start + 2] = rng.uniform(.2, 2.) * J
    rotation, _ = np.linalg.qr(rng.normal(size=(size, size)))
    return rotation @ canonical @ rotation.T


def coupled_face(internal, adjustment, omitted):
    """A feasible covariance whose weighted block is pointwise optimal."""
    upper = absolute_skew(internal) / 2
    residual = omitted - adjustment.T @ internal @ adjustment
    cross = upper @ adjustment
    lower = adjustment.T @ upper @ adjustment + absolute_skew(residual) / 2
    covariance = np.block([[upper, cross], [cross.T, lower]])
    return covariance, residual


def pfaffian_wall(coupling, alpha, t):
    """A rank-four skew block in a chart of the rank-two wall."""
    anchor = alpha * J
    elimination = np.linalg.solve(anchor, coupling)
    bottom = t * J - coupling.T @ elimination
    matrix = np.block([[anchor, coupling], [-coupling.T, bottom]])
    chart_vectors = np.vstack([-elimination, np.eye(2)])
    return matrix, chart_vectors


def folded_gaussian_wall_moment(cutoff):
    """Integral E[1/(2|T|); cutoff <= |T| <= 1], T standard normal."""
    log_t = np.linspace(np.log(cutoff), 0., 8193)
    density = np.exp(-np.exp(2 * log_t) / 2) / sqrt(2 * pi)
    return float(np.trapezoid(density, log_t))


def commutator_gram(scored, omitted):
    """Trace moments of the upper triangle of K followed by one column of L."""
    def commutator(a, b):
        return -1j * (a @ b - b @ a)

    vectors = [commutator(scored[i], scored[j]) for i in range(len(scored))
               for j in range(i + 1, len(scored))]
    vectors.extend(commutator(observable, omitted) for observable in scored)
    basis = np.stack(vectors)
    return np.einsum("aij,bji->ab", basis, basis).real / len(omitted)


def qutrit_commutator_moments():
    """Tracial Gram checks for a scored SU(2) and two omitted observables."""
    e = np.eye(3)
    e12 = np.outer(e[0], e[1])
    e13 = np.outer(e[0], e[2])
    scale = sqrt(3 / 2)
    scored = scale * np.array([
        e12 + e12.T,
        -1j * (e12 - e12.T),
        np.diag([1., -1., 0.]),
    ])
    spectators = [np.diag([1., 1., -2.]) / sqrt(2), scale * (e13 + e13.T)]
    return [commutator_gram(scored, omitted) for omitted in spectators]


def five_level_commutator_moments():
    """A full-support four-score even block, with two choices of spectator."""
    e = np.eye(5)
    transitions = [np.outer(e[0], e[index]) for index in range(1, 4)]
    scale = sqrt(5 / 2)
    scored = [scale * (transition + transition.T) for transition in transitions]
    scored.append(sqrt(5 / 12) * np.diag([3., -1., -1., -1., 0.]))
    first = transitions[0]
    spectators = [np.diag([1., 1., 1., 1., -4.]) / 2, -1j * scale * (first - first.T)]
    return [commutator_gram(scored, omitted) for omitted in spectators]


class SingularFaceChecks(unittest.TestCase):
    def test_coupled_support_and_residual(self):
        rng = np.random.default_rng(38879)
        for size, pair_count in ((2, 1), (3, 1), (4, 2), (4, 1), (5, 2), (5, 0)):
            q = 3
            k = skew_with_rank(size, pair_count, rng)
            v = rng.normal(size=(size, q))
            omitted = skew_with_rank(q, 1, rng)
            l = k @ v
            g = np.block([[k, l], [-l.T, omitted]])
            covariance, residual = coupled_face(k, v, omitted)
            complex_constraint = covariance + .5j * g
            self.assertGreaterEqual(np.linalg.eigvalsh(complex_constraint)[0], -2e-12)
            self.assertAlmostEqual(
                np.trace(covariance[:size, :size]), np.linalg.norm(k, ord="nuc") / 2,
                places=12,
            )
            transform = np.eye(size+q)
            transform[:size, size:] = -v
            zeros = np.zeros_like(l)
            skew_diagonal = np.block([[k, zeros], [zeros.T, residual]])
            np.testing.assert_allclose(transform.T @ g @ transform, skew_diagonal, atol=2e-13)
            expected = (absolute_skew(skew_diagonal) + 1j * skew_diagonal) / 2
            np.testing.assert_allclose(transform.T @ complex_constraint @ transform,
                                       expected, atol=2e-13)

            # Compare the minimum in coordinates with a non-scalar positive range weight.
            range_root = np.diag(np.linspace(.5, 2., size))
            inverse = np.diag(np.r_[1 / np.diag(range_root), np.ones(q)])
            w = np.diag(np.r_[np.diag(range_root) ** 2, np.zeros(q)])
            physical_covariance = inverse @ covariance @ inverse
            self.assertAlmostEqual(np.trace(w @ physical_covariance),
                                   np.linalg.norm(k, ord="nuc") / 2, places=12)

    def test_cross_block_schur_for_arbitrary_rank(self):
        rng = np.random.default_rng(38883)
        for size, pair_count in ((3, 1), (4, 1), (6, 2), (7, 3)):
            k = skew_with_rank(size, pair_count, rng)
            v = rng.normal(size=(size, 2))
            l = k @ v
            values, vectors = np.linalg.eigh(1j * k)
            positive_vectors = vectors[:, values > 1e-12]
            projector = positive_vectors @ positive_vectors.conj().T
            cross = 1j * projector @ l
            np.testing.assert_allclose(cross.imag, l / 2, atol=2e-13)
            np.testing.assert_allclose(cross.real, absolute_skew(k) @ v / 2, atol=2e-13)
            inverse_positive = (
                positive_vectors / values[values > 1e-12]
            ) @ positive_vectors.conj().T
            schur_term = cross.conj().T @ inverse_positive @ cross
            expected_trace = np.trace(l.T @ np.linalg.pinv(absolute_skew(k), rcond=1e-12) @ l) / 2
            self.assertAlmostEqual(np.trace(schur_term).real, expected_trace, places=12)

    def test_rank_four_pfaffian_wall(self):
        b = np.array([[.2, -.6], [.7, .1]])
        l = np.array([0., 0., 1., 0.])
        observed = []
        for t in (2.**-5, 2.**-10, 2.**-15):
            k, chart_vectors = pfaffian_wall(b, 1.4, t)
            pfaffian = k[0, 1] * k[2, 3] - k[0, 2] * k[1, 3] + k[0, 3] * k[1, 2]
            self.assertAlmostEqual(pfaffian, 1.4 * t, places=12)
            x = chart_vectors[:, 0]
            schur_trace = l @ np.linalg.solve(absolute_skew(k), l) / 2
            lower = (x @ l) ** 2 / (2 * np.linalg.norm(x) * np.linalg.norm(k @ x))
            self.assertGreaterEqual(schur_trace + 1e-8, lower)
            observed.append(t * schur_trace)
        self.assertLess(abs(observed[-1] - observed[-2]), 1e-5)

        expected_log_slope = 1 / sqrt(2 * pi)
        cutoff = np.exp(-np.array([2., 8., 32.]))
        errors = [abs(folded_gaussian_wall_moment(e) / -np.log(e) - expected_log_slope)
                  for e in cutoff]
        self.assertTrue(errors[2] < errors[1] < errors[0])
        self.assertLess(errors[2], .004)

    def test_qutrit_kernel_obstruction(self):
        commuting, off_block = qutrit_commutator_moments()
        np.testing.assert_allclose(commuting, np.diag([6., 6., 6., 0., 0., 0.]), atol=2e-14)
        np.testing.assert_allclose(off_block, np.diag([6., 6., 6., 1.5, 1.5, 1.5]), atol=2e-14)
        # An independent isotropic cross column has positive variance on every
        # unit kernel direction, unlike K times a fixed vector.
        rng = np.random.default_rng(6940)
        k = skew_with_rank(3, 1, rng)
        _, _, singular_basis = np.linalg.svd(k)
        kernel = singular_basis[-1]
        leakage_variance = kernel @ off_block[3:, 3:] @ kernel
        self.assertAlmostEqual(leakage_variance, 1.5)
        self.assertAlmostEqual(kernel @ k @ rng.normal(size=3), 0.)

    def test_five_level_full_support_even_block(self):
        internal = [2.5, 2.5, 20 / 3, 2.5, 20 / 3, 20 / 3]
        commuting, off_block = five_level_commutator_moments()
        np.testing.assert_allclose(commuting, np.diag(internal + [0.] * 4), atol=2e-14)
        np.testing.assert_allclose(off_block, np.diag(internal + [10., 2.5, 2.5, 20 / 3]),
                                   atol=2e-14)


def examples():
    commuting, off_block = qutrit_commutator_moments()
    print("qutrit scored Pauli block, internal covariance diagonal:",
          commuting.diagonal()[:3])
    print("commuting omitted observable, cross covariance diagonal:",
          commuting.diagonal()[3:])
    print("off-block omitted observable, cross covariance diagonal:",
          off_block.diagonal()[3:])
    print("conditional kernel leakage variance=1.5 for the off-block observable")
    _, even_block = five_level_commutator_moments()
    print("five-level four-score model, internal covariance diagonal:", even_block.diagonal()[:6])
    print("independent noncommuting spectator covariance diagonal:", even_block.diagonal()[6:])
    print("logarithmic slope, independent cross column on a Gaussian wall:",
          f"{1 / sqrt(2 * pi):.8f}")
    for length in (2., 8., 32.):
        moment = folded_gaussian_wall_moment(np.exp(-length))
        print(f"log(1/cutoff)={length:4.0f}, truncated trace={moment:.8f}, "
              f"trace/log(1/cutoff)={moment / length:.8f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--examples", action="store_true")
    args, extra = parser.parse_known_args()
    if args.examples:
        examples()
    else:
        unittest.main(argv=[__file__, *extra])
