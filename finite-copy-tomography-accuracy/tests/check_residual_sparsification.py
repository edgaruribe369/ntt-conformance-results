"""Dense checks of augmented residual whitening on several Schur irreps."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from itertools import combinations, product

import numpy as np


def generators(d):
    """Hermitian traceless generators orthonormal in normalized trace."""
    eye = np.eye(d)
    norm = np.sqrt(d / 2)
    mats = []
    for a, b in combinations(range(d), 2):
        term = np.outer(eye[a], eye[b])
        mats.extend((norm * (term + term.T), -1j * norm * (term - term.T)))
    for k in range(1, d):
        diag = np.zeros(d)
        diag[:k] = 1
        diag[k] = -k
        mats.append(np.diag(diag) * np.sqrt(d / (k * (k + 1))))
    return np.array(mats)


def random_unitary(d, rng):
    return np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))[0]


def fundamental_frame(d, rng):
    """A union of orthonormal bases of coherent vectors."""
    vectors = np.concatenate([random_unitary(d, rng) for _ in range(5)], axis=1).T
    return generators(d), vectors, np.full(len(vectors), 1 / 5)


def tensor_generators(d, basis):
    return np.array([
        basis.conj().T @ (np.kron(x, np.eye(d)) + np.kron(np.eye(d), x)) @ basis
        for x in generators(d)
    ])


def symmetric_frame(d):
    """Exact coherent marginal from axes and third-root phases."""
    sites = np.eye(d * d).reshape(d, d, d * d)
    basis = [sites[a, a] for a in range(d)]
    basis += [(sites[a, b] + sites[b, a]) / np.sqrt(2) for a, b in combinations(range(d), 2)]
    basis = np.column_stack(basis)
    phases = np.exp(2j * np.pi * np.arange(3) / 3)
    vectors = [np.array(phase) / np.sqrt(d) for phase in product(phases, repeat=d)]
    probability = [d / ((d + 1) * 3**d)] * len(vectors)
    vectors += list(np.eye(d))
    probability += [1 / (d * (d + 1))] * d
    projectors = np.array([basis.conj().T @ np.kron(v, v) for v in vectors])
    return tensor_generators(d, basis), projectors, basis.shape[1] * np.array(probability)


def antisymmetric_frame(d, rng):
    """Several orthonormal wedge bases of decomposable coherent vectors."""
    sites = np.eye(d * d).reshape(d, d, d * d)
    pairs = list(combinations(range(d), 2))
    basis = np.column_stack([(sites[a, b] - sites[b, a]) / np.sqrt(2) for a, b in pairs])
    vectors = []
    for _ in range(5):
        unitary = random_unitary(d, rng)
        rotation = basis.conj().T @ np.kron(unitary, unitary) @ basis
        vectors.extend(rotation.T)
    return tensor_generators(d, basis), np.array(vectors), np.full(len(vectors), 1 / 5)


def check(generators, basis, weights, rng):
    dimension = basis.shape[1]
    eye = np.eye(dimension)
    scores = np.einsum("ni,aij,nj->na", basis.conj(), generators, basis).real
    casimir = np.sum(generators @ generators, axis=0)
    c = casimir.trace().real / dimension
    np.testing.assert_allclose(casimir, c * eye, atol=1e-11)
    lengths = np.einsum("na,na->n", scores, scores)
    np.testing.assert_allclose(lengths, lengths[0], atol=1e-11)
    q = c - lengths[0]
    residuals = generators[None] - scores[..., None, None] * eye
    terms = np.einsum("naij,nj->nai", residuals, basis)
    np.testing.assert_allclose(np.sum(np.abs(terms)**2, axis=(1, 2)), q, atol=1e-11)
    zero_on_ray = 2 * (lengths[:, None, None] * eye - np.einsum("na,aij->nij", scores, generators))
    np.testing.assert_allclose(zero_on_ray @ basis[..., None], 0, atol=1e-11)
    assert np.min(np.linalg.eigvalsh(zero_on_ray)) > -1e-11
    augmented = np.concatenate((basis[:, None, :], terms / np.sqrt(q)), axis=1)
    base = np.einsum("n,nai,nbj->aibj", weights, augmented, augmented.conj())
    np.testing.assert_allclose(base[0, :, 0, :], eye, atol=1e-11)
    np.testing.assert_allclose(np.einsum("aiaj->ij", base[1:, :, 1:, :]), eye, atol=1e-11)
    worst_ratio = 0.0
    for delta in (0.02, 0.1, 0.3):
        # Perturb the exact weights in the Loewner interval. This tests the
        # stability implication of sparsification, without using its selector.
        w = weights * (1 + delta * rng.random(len(weights)))
        perturbed = np.einsum("n,nai,nbj->aibj", w, augmented, augmented.conj())
        mixed = perturbed[1:, :, 0, :]
        S = perturbed[0, :, 0, :]
        comm = generators @ S - S @ generators
        np.testing.assert_allclose(comm, np.sqrt(q) * (mixed - mixed.conj().transpose(0, 2, 1)), atol=1e-11)
        assert np.sum(np.abs(comm)**2) <= 4*q*delta**2*dimension + 1e-11
        vals, vecs = np.linalg.eigh(S)
        W = (vecs * (vals**(-0.5))) @ vecs.conj().T
        out = basis @ W.T
        np.testing.assert_allclose(np.einsum("n,ni,nj->ij", w, out, out.conj()), eye, atol=1e-11)
        new_scores = np.einsum("ni,aij,nj->na", out.conj(), generators, out).real
        normalization = np.sum(np.abs(out)**2, axis=1)
        observed_excess = np.sum(w * (normalization * lengths[0] -
                                      np.sum(new_scores**2, axis=1) / normalization)) / dimension
        bound = 2.25 * (1 + delta) * delta**2 * q
        assert -1e-11 < observed_excess <= bound + 1e-11
        worst_ratio = max(worst_ratio, observed_excess / bound)
    return worst_ratio


if __name__ == "__main__":
    rng = np.random.default_rng(4601)
    paths = [
        ("fundamental", d, fundamental_frame(d, rng)) for d in (2, 3, 4, 5)
    ] + [
        ("symmetric square", d, symmetric_frame(d)) for d in (2, 3, 4)
    ] + [
        ("antisymmetric square", d, antisymmetric_frame(d, rng)) for d in (3, 4, 5)
    ]
    for family, dimension, frame in paths:
        ratio = check(*frame, rng)
        print(f"d={dimension}, {family}: maximum observed excess/bound {ratio:.6f}")
    print("30 varied block residual, commutator, whitening and Fisher checks passed.")
