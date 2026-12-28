"""Check the two-copy K-orbit formula against sampled quantum seeds."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import sqrt

import numpy as np


def sectors(dimension):
    computational = np.eye(dimension**2).reshape(dimension, dimension, -1)
    symmetric, antisymmetric = [], []
    for i in range(dimension):
        symmetric.append(computational[i, i])
        for j in range(i + 1, dimension):
            symmetric.append((computational[i, j] + computational[j, i]) / sqrt(2))
            antisymmetric.append((computational[i, j] - computational[j, i]) / sqrt(2))
    return [np.column_stack(symmetric), np.column_stack(antisymmetric)]


def sector_moment(state, dimension):
    marginal = np.trace(state.reshape((dimension,) * 4), axis1=1, axis2=3)
    return 2 * marginal - (2 / dimension) * np.eye(dimension)


def random_state(size, rng):
    rank = int(rng.integers(1, size + 1))
    source = rng.normal(size=(size, rank)) + 1j * rng.normal(size=(size, rank))
    mixture = source @ source.conj().T
    mixture /= np.trace(mixture)
    return mixture


def seed_trace(conditional, conditional_probs, sector_probs, dimension):
    weighted_probs = conditional_probs * sector_probs[None, :]
    masses = np.sum(weighted_probs, axis=1)
    weighted_moments = np.einsum("ij,ijst->ist", weighted_probs, conditional)
    norms = np.sum(abs(weighted_moments)**2, axis=(1, 2))
    return dimension * np.sum(norms[masses > 1e-15] / masses[masses > 1e-15])


def check(dimension, rng):
    blocks = sectors(dimension)
    sector_probs = np.array([block.shape[1] for block in blocks]) / dimension**2
    highest = []
    for block in blocks:
        vector = block[:, 0]
        pure = np.outer(vector, vector.conj())
        highest.append(sector_moment(pure, dimension))
    full = 3 * (dimension - 1)
    one = full - (dimension**2 - 1) / (2 * dimension)
    np.testing.assert_allclose(
        seed_trace(np.array([highest]), np.ones((1, 2)), sector_probs, dimension), one, atol=1e-13
    )
    np.testing.assert_allclose(
        seed_trace(np.tile(highest, (2, 1, 1, 1)), np.eye(2), sector_probs, dimension), full, atol=1e-13
    )
    for categories, limit in ((1, one), (2, full)):
        for _ in range(256):
            prob = rng.dirichlet(np.ones(categories), size=2).T
            sampled = []
            for _ in range(categories):
                conditional = []
                for block in blocks:
                    mixture = random_state(block.shape[1], rng)
                    state = block @ mixture @ block.conj().T
                    conditional.append(sector_moment(state, dimension))
                sampled.append(conditional)
            value = seed_trace(np.array(sampled), prob, sector_probs, dimension)
            assert value <= limit + 1e-11


if __name__ == "__main__":
    rng = np.random.default_rng(835778)
    for dimension in range(2, 7):
        check(dimension, rng)
    print("2560 sampled two-copy covariant seeds satisfy the K-orbit bounds; all 10 aligned-seed witnesses attain.")
