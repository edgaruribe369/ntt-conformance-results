"""Local checks for Cartan projection and the critical Fisher face."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import argparse
from math import log, sqrt
import unittest

import numpy as np


def score_basis(d):
    """Hermitian basis orthonormal in trace/d, with the Cartan at the end."""
    eye = np.eye(d, dtype=complex)
    scores = []
    for row in range(d):
        for col in range(row + 1, d):
            unit = np.outer(eye[row], eye[col])
            scores.extend((sqrt(d / 2) * (unit + unit.T),
                           sqrt(d / 2) * (-1j * (unit - unit.T))))
    for size in range(1, d):
        tag = np.zeros(d)
        tag[:size] = 1
        tag[size] = -size
        scores.append(sqrt(d / (size * (size + 1))) * np.diag(tag))
    return np.array(scores)


def coordinates(matrices, basis):
    return np.einsum("aij,bij->ab", basis.conj(), matrices).real / basis.shape[1]


def haar_unitary(d, rng):
    normal = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    q, r = np.linalg.qr(normal)
    return q * (r.diagonal() / np.abs(r.diagonal()))


def model(basis, unitary, eigenvalues):
    """Tracial skew draw and its orthonormal kernel coordinates."""
    d = unitary.shape[0]
    operator = (unitary * eigenvalues) @ unitary.conj().T
    brackets = -1j * (operator @ basis - basis @ operator)
    skew = coordinates(brackets, basis)
    cartan = coordinates(unitary @ basis[-(d - 1):] @ unitary.conj().T, basis)
    return skew, cartan


def schur_trace(skew_block, cross, tol=1e-11):
    """Complex Schur trace and real kernel residual for the contacting face."""
    spectrum, vectors = np.linalg.eigh(1j * skew_block)
    folded = np.abs(spectrum)
    coordinates_in_eigenspace = vectors.conj().T @ cross
    positive = folded > tol
    trace = 0.5 * np.sum(
        np.abs(coordinates_in_eigenspace[positive]) ** 2 / folded[positive, None]
    )
    residual = np.linalg.norm(coordinates_in_eigenspace[~positive])
    return trace, residual


def cosine_sine_frame(cartan, omitted):
    """Return aligned omitted, scored and active bases and projection singulars."""
    left, singulars, right_adjoint = np.linalg.svd(
        cartan.T @ omitted, full_matrices=False
    )
    aligned_omitted = omitted @ right_adjoint.T
    kernel = cartan @ left
    active_lengths = np.sqrt(1 - singulars**2)
    active = (aligned_omitted - kernel * singulars) / active_lengths
    scored_slice = active * singulars - kernel * active_lengths
    joined = np.column_stack((cartan, active))
    active_rest = np.linalg.qr(joined, mode="complete")[0][:, joined.shape[1]:]
    kernel_rest = cartan @ np.linalg.qr(left, mode="complete")[0][:, len(singulars):]
    return (aligned_omitted, np.column_stack((scored_slice, active_rest, kernel_rest)),
            np.column_stack((active, active_rest)), singulars, active_lengths)


def positive_frequency_sum(skew):
    return 0.5 * np.sum(np.abs(np.linalg.eigvalsh(1j * skew)))


def wall_example(d, projection_frequency, weight):
    """Exact critical wall, with a second small weight on the omitted Cartan."""
    basis = score_basis(d)
    theta = np.arccos(projection_frequency) / 2
    c, s = np.cos(theta), np.sin(theta)
    unitary = np.eye(d)
    unitary[:2, :2] = ((c, -s), (s, c))
    eigenvalues = np.arange(d) - (d - 1) / 2
    skew, cartan = model(basis, unitary, eigenvalues)
    scored_size = d * (d - 1)
    block = skew[:scored_size, :scored_size]
    cross = skew[:scored_size, scored_size:]
    diag_projection = cartan[scored_size:, :]
    scale = np.r_[np.ones(scored_size), np.full(d - 1, sqrt(weight))]
    trace, _ = schur_trace(block, cross)
    small = np.linalg.svd(diag_projection, compute_uv=False)[-1]
    increment = positive_frequency_sum(skew * scale[:, None] * scale) - positive_frequency_sum(block)
    return small, trace, increment


def qutrit_inverse_moment(order=64):
    """Integrate the radial linear density of a nonprojector qutrit orbit."""
    nodes, weights = np.polynomial.legendre.leggauss(order)
    inradius = sqrt(3) / 2
    central_density = 2 / sqrt(3)
    angle = nodes * np.pi / 6
    outer = inradius / np.cos(angle)
    radius = (nodes + 1) / 2 * outer[:, None]
    volume_weight = weights[None, :] * outer[:, None] / 2
    density = central_density * (1 - radius / outer[:, None])
    angular_weight = weights * np.pi / 6
    mass = 6 * (angular_weight @ (density * volume_weight * radius).sum(axis=1))
    inverse_moment = 6 * (angular_weight @ (density * volume_weight).sum(axis=1))
    return mass, inverse_moment


class CartanOmissionChecks(unittest.TestCase):
    def test_cosine_sine_compression_and_weighted_bound(self):
        rng = np.random.default_rng(728)
        for d in (3, 4, 5):
            basis = score_basis(d)
            for k in range(1, d - 1):
                omitted = np.linalg.qr(rng.normal(size=(d*d-1, k)))[0]
                for _ in range(3):
                    unitary = haar_unitary(d, rng)
                    eigenvalues = np.sort(rng.normal(size=d))
                    eigenvalues -= eigenvalues.mean()
                    skew, cartan = model(basis, unitary, eigenvalues)
                    aligned, scored, active, t, m = cosine_sine_frame(cartan, omitted)
                    np.testing.assert_allclose(skew @ cartan, 0, atol=2e-13)
                    np.testing.assert_allclose(scored.T @ scored, np.eye(scored.shape[1]), atol=2e-12)
                    np.testing.assert_allclose(scored.T @ aligned, 0, atol=2e-12)
                    dim_active = active.shape[1]
                    scaling = np.r_[t, np.ones(dim_active-k)]
                    active_block = active.T @ skew @ active
                    predicted = active_block * scaling[:, None] * scaling
                    internal = scored.T @ skew @ scored
                    cross = scored.T @ skew @ aligned
                    np.testing.assert_allclose(internal[:dim_active,:dim_active], predicted, atol=2e-13)
                    np.testing.assert_allclose(internal[:,dim_active:], 0, atol=2e-13)
                    np.testing.assert_allclose(cross, internal[:,:k] * (m/t), atol=2e-12)
                    # Test weighted congruence that mixes active and kernel directions.
                    q = np.linalg.qr(rng.normal(size=internal.shape))[0]
                    eigs = np.linspace(0.35, 2.1, internal.shape[0])
                    sqrt_weight = (q * np.sqrt(eigs)) @ q.T
                    weighted_trace, residual = schur_trace(
                        sqrt_weight @ internal @ sqrt_weight, sqrt_weight @ cross
                    )
                    bound = 0.5 * sqrt(eigs[-1]/eigs[0]) * np.linalg.norm(skew, 2) * np.sum(1/t)
                    self.assertLess(weighted_trace, bound)
                    self.assertLess(residual, 2e-10)

    def test_critical_cartan_wall_and_support_increment(self):
        for d in (3, 4, 5):
            for soft in (0.25, 0.025, 0.0025, 0.00025):
                for result_weight in (0.001, 0.03):
                    actual = wall_example(d, soft, result_weight)
                    expected = (soft, (1-soft**2)/(2*soft),
                                sqrt(soft**2+result_weight*(1-soft**2))-soft)
                    np.testing.assert_allclose(actual, expected, atol=5e-10, rtol=3e-10)

    def test_qutrit_diagonal_moment(self):
        mass, inverse_moment = qutrit_inverse_moment()
        self.assertAlmostEqual(mass, 1, places=13)
        self.assertAlmostEqual(inverse_moment, 3 * log(3), places=13)


def print_examples():
    mass, inverse_moment = qutrit_inverse_moment()
    print(f"qutrit nonprojector diagonal density mass: {mass:.12f}")
    print(f"mean reciprocal projected norm: {inverse_moment:.12f} (3 log 3)")
    print("five-level Cartan wall, gap Δ=1, added weight 0.001")
    print("projected singular value | Schur trace | product | support increment")
    for soft in (0.25, 0.025, 0.0025, 0.00025):
        t, trace, increment = wall_example(5, soft, 0.001)
        print(f"{t:10.6f} {trace:14.8f} {t * trace:10.8f} {increment:14.10f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--examples", action="store_true")
    args, extra = parser.parse_known_args()
    if args.examples:
        print_examples()
    else:
        unittest.main(argv=[__file__, *extra])
