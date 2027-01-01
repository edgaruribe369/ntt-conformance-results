#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check exact receiver-side decoding of the canonical sign code."""

from itertools import product

import numpy as np


def coordinates(prime, sites):
    return np.array(list(product(range(prime), repeat=sites)))


def numerical_distribution(logical, check_ppt=False):
    """Compare the actual receiver density matrix with all flagged outputs."""
    prime = 3
    sites = 3
    dimension = prime**sites
    plus_dimension = prime**2
    minus_dimension = prime
    points = coordinates(prime, sites)
    plus_points = coordinates(prime, 2)
    radix = prime ** np.arange(sites - 1, -1, -1)
    transform = np.array([[1, 1, 0], [0, 1, 0], [0, 0, -1]])
    midpoint_shift = pow(2, -1, prime) * (transform - np.eye(sites, dtype=int))
    # Plus Jordan quotient is x_2, minus scalar quotient is x_3.
    quotient = prime * points[:, 1] + points[:, 2]
    embedding = np.eye(prime**2)[quotient] / np.sqrt(prime)
    seed = embedding @ logical @ embedding.T

    receiver = np.zeros((dimension**2, dimension**2), dtype=complex)
    for relative in points:
        alice = (points + (midpoint_shift + np.eye(sites, dtype=int)) @ relative) % prime
        bob = (points + midpoint_shift @ relative) % prime
        index = dimension * (alice @ radix) + bob @ radix
        receiver[np.ix_(index, index)] += seed.T / dimension
    if check_ppt:
        partial_transpose = receiver.reshape((dimension,) * 4).transpose(0, 3, 2, 1)
        assert np.linalg.eigvalsh(partial_transpose.reshape(dimension**2, dimension**2))[0] > -2e-12
    dims = (plus_dimension, minus_dimension, plus_dimension, minus_dimension)
    receiver = receiver.reshape(dims * 2).transpose(0, 3, 2, 1, 4, 7, 6, 5)
    receiver = receiver.reshape(dimension, dimension, dimension, dimension)

    phase = np.exp(2j * np.pi / prime)
    fourier_plus = phase ** (-plus_points @ plus_points.T) / np.sqrt(plus_dimension)
    minus_points = np.arange(prime)
    fourier_minus = phase ** (-np.outer(minus_points, minus_points)) / np.sqrt(prime)
    decoder = np.kron(fourier_plus, fourier_minus)
    in_fourier = np.einsum("ai,ijkm,bk->ajbm", decoder, receiver, decoder.conj(), optimize=True)
    expected = np.zeros_like(in_fourier)
    for outcome, momentum in enumerate(points):
        clock = phase ** (-points @ momentum)
        expected[outcome, :, outcome, :] = (
            clock[:, None] * seed.T * clock.conj()[None, :] / dimension
        )
    np.testing.assert_allclose(in_fourier, expected, atol=2e-12)


def main():
    dimension = 9
    rng = np.random.default_rng(920)
    matrix = rng.standard_normal((dimension, 4)) + 1j * rng.standard_normal((dimension, 4))
    mixed = matrix @ matrix.conj().T
    numerical_distribution(mixed / np.trace(mixed))
    coin = np.eye(3).reshape(-1) / np.sqrt(3)
    numerical_distribution(np.outer(coin, coin))
    computational = np.eye(3)
    first, middle, last = computational
    uniform = np.ones(3) / np.sqrt(3)
    tiles = np.column_stack([
        np.kron(first, (first - middle) / np.sqrt(2)),
        np.kron(last, (middle - last) / np.sqrt(2)),
        np.kron((first - middle) / np.sqrt(2), last),
        np.kron((middle - last) / np.sqrt(2), first),
        np.kron(uniform, uniform),
    ])
    np.testing.assert_allclose(tiles.T @ tiles, np.eye(5), atol=2e-12)
    numerical_distribution((np.eye(9) - tiles @ tiles.T) / 4, check_ppt=True)
    print("Verified all 27 Fourier flags for a complex mixed input, a Bell state, and the PPT Tiles state")


if __name__ == "__main__":
    main()
