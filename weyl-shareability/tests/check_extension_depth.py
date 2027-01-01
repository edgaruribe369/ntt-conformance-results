#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check exact regular-slope Weyl shareability examples by direct purification."""
from itertools import product

import numpy as np


def model(prime, slope, seed):
    """Return both pair marginals and the gauge purification."""
    size = len(slope)
    positions = np.array(list(product(range(prime), repeat=size)))
    index = {tuple(v): i for i, v in enumerate(positions)}
    dimension = len(index)
    half = pow(2, -1, prime)
    identity = np.eye(size, dtype=int)
    c = half * (identity + slope)
    b = identity - c
    state = np.zeros((dimension, dimension, dimension), dtype=complex)
    for j, position in enumerate(positions):
        for r, gauge in enumerate(positions):
            alice = index[tuple((position + c @ gauge) % prime)]
            bob = index[tuple((position - b @ gauge) % prime)]
            state[alice, bob, r] = seed[j] / np.sqrt(dimension)
    ab_matrix = state.reshape(dimension**2, dimension)
    ae_matrix = state.transpose(0, 2, 1).reshape(dimension**2, dimension)
    return ab_matrix @ ab_matrix.conj().T, ae_matrix @ ae_matrix.conj().T, state


def test_single_sites():
    for prime, slope in ((3, 0), (5, 3), (7, 3)):
        seed = np.zeros(prime)
        seed[1], seed[-1] = 1 / np.sqrt(2), -1 / np.sqrt(2)
        ab, ae, state = model(prime, np.array([[slope]]), seed)
        np.testing.assert_allclose(ae, ab, atol=2e-12)
        np.testing.assert_allclose(state.transpose(0, 2, 1), -state, atol=2e-12)
        if prime == 3:
            conjugate_gauge = state[:, :, (-np.arange(prime)) % prime]
            np.testing.assert_allclose(
                conjugate_gauge.transpose(2, 1, 0), -conjugate_gauge, atol=2e-12
            )
        else:
            positions = [prime * a + b for a, b in product((1, prime - 1), repeat=2)]
            filtered = ab[np.ix_(positions, positions)]
            np.testing.assert_allclose(np.trace(filtered), 1 / prime, atol=2e-12)
            target = np.array([1, 0, 0, -1]) / np.sqrt(2)
            np.testing.assert_allclose(
                filtered * prime, np.outer(target, target), atol=2e-12
            )
    print("Verified the qutrit and two higher-prime extensions and Bell projection")


def test_anisotropic_extension():
    prime = 5
    seed = np.zeros((prime, prime))
    seed[1, 0], seed[-1, 0] = 1 / np.sqrt(2), -1 / np.sqrt(2)
    ab, ae, _ = model(prime, np.diag([3, 2]), seed.ravel())
    dimension = prime**2
    permutation = np.zeros((dimension, dimension))
    for x, y in product(range(prime), repeat=2):
        permutation[prime * x + (3 * y) % prime, prime * x + y] = 1
    receiver_unitary = np.kron(np.eye(dimension), permutation)
    np.testing.assert_allclose(
        receiver_unitary @ ae @ receiver_unitary.T, ab, atol=2e-12
    )
    print("Verified anisotropic extension by a local rescaling of the gauge factor")


def common_pair_support(pair_state, prime, receivers):
    """Intersection where each Alice--receiver marginal can be supported."""
    spectrum, basis = np.linalg.eigh(pair_state)
    support = basis[:, spectrum > 1e-10]
    pair_projector = support @ support.conj().T
    remaining = np.eye(prime ** (receivers - 1))
    pair_projector = np.kron(pair_projector, remaining)
    dimensions = (prime,) * (receivers + 1)
    projector_tensor = pair_projector.reshape(dimensions + dimensions)
    total = np.zeros_like(pair_projector)
    for receiver in range(1, receivers + 1):
        permutation = list(range(receivers + 1))
        permutation[1], permutation[receiver] = permutation[receiver], permutation[1]
        tensor_permutation = permutation + [axis + len(permutation) for axis in permutation]
        total += projector_tensor.transpose(tensor_permutation).reshape(total.shape)
    values = np.linalg.eigvalsh(total)
    return np.count_nonzero(np.abs(values - receivers) < 1e-9)


def test_extension_depth():
    for prime, slope in ((3, 0), (5, 3)):
        seed = np.zeros(prime)
        seed[1], seed[-1] = 1 / np.sqrt(2), -1 / np.sqrt(2)
        ab, _, _ = model(prime, np.array([[slope]]), seed)
        assert common_pair_support(ab, prime, 2) >= 1
        assert common_pair_support(ab, prime, 3) == 0
        if prime == 5:
            positions = [prime * a + b for a in range(prime) for b in (1, prime - 1)]
            conditional = ab[np.ix_(positions, positions)]
            np.testing.assert_allclose(np.trace(conditional), 2 / prime, atol=2e-12)
            conditional *= prime / 2
            spectrum = np.linalg.eigvalsh(conditional)
            np.testing.assert_allclose(spectrum[-3:], [1 / 4, 1 / 4, 1 / 2], atol=2e-12)
            alice = np.einsum("abcb->ac", conditional.reshape(prime, 2, prime, 2))
            np.testing.assert_allclose(np.linalg.eigvalsh(alice)[-4:], np.ones(4) / 4,
                                       atol=2e-12)
    print("Verified absent common three-pair support and the reverse hashing example")


if __name__ == "__main__":
    test_single_sites()
    test_anisotropic_extension()
    test_extension_depth()
