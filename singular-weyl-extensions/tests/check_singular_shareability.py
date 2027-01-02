#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Cross-check singular-clock extension criteria by finite support equations."""

from itertools import product

import numpy as np


TOLERANCE = 3e-9


def points(prime, length):
    return np.array(list(product(range(prime), repeat=length)), dtype=int)


def indices(coordinates, prime):
    powers = prime ** np.arange(coordinates.shape[-1] - 1, -1, -1)
    return (coordinates % prime) @ powers


def unit(vector):
    vector = np.asarray(vector, dtype=complex)
    return vector / np.linalg.norm(vector)


def common_support(seed, matrix, prime):
    """Test every conserved position-sum sector of the two support spaces."""
    grid = points(prime, len(matrix))
    dimension = len(grid)
    shifted_grid = grid @ matrix.T
    left = grid[:, None, :] + shifted_grid[None, :, :]
    right = left.transpose(1, 0, 2)
    equations = np.zeros((dimension**2, 2 * dimension), dtype=complex)
    rows = np.arange(dimension**2)
    second_gauge = np.repeat(np.arange(dimension), dimension)
    first_gauge = np.tile(np.arange(dimension), dimension)
    for center in grid:
        equations[rows, first_gauge] = seed[indices(left - center, prime)].ravel()
        equations[rows, dimension + second_gauge] = -seed[indices(right - center, prime)].ravel()
        if np.linalg.svd(equations, compute_uv=False)[-1] < TOLERANCE:
            return True
    return False


def weyl_means(seed, labels, prime):
    sites = len(labels[0]) // 2
    shifts, clocks = np.hsplit(labels, 2)
    grid = points(prime, sites)
    exponent = np.einsum("vjd,vd->vj", grid[None] + pow(2, -1, prime) * shifts[:, None], clocks)
    roots = np.exp(2j * np.pi * np.arange(prime) / prime)
    image = seed[indices(grid[None] + shifts[:, None], prime)]
    return np.sum(image.conj() * roots[exponent % prime] * seed[None], axis=1)


def span_vectors(labels, prime):
    universe = {tuple(np.zeros(labels.shape[1], dtype=int))}
    for vector in labels:
        if tuple(vector) in universe:
            continue
        current = np.array(sorted(universe))
        for coefficient in range(1, prime):
            universe.update(map(tuple, (current + coefficient * vector) % prime))
    return np.array(sorted(universe))


def single_sector_criterion(seed, matrix, prime, nilpotent):
    sites = len(matrix)
    labels = points(prime, 2 * sites)
    means = weyl_means(seed, labels, prime)
    supported = np.abs(means) > TOLERANCE
    coordinate_map = lambda rows: np.hstack((rows[:, :sites] @ matrix.T,
                                                rows[:, sites:] @ matrix)) % prime
    mapped = means[indices(coordinate_map(labels), prime)]
    if nilpotent:
        return bool(np.allclose(np.abs(mapped[supported]), 1, atol=TOLERANCE))
    if not np.allclose(np.abs(mapped), np.abs(means), atol=TOLERANCE):
        return False
    supported_labels = labels[supported]
    position, clock = np.hsplit(supported_labels, 2)
    form_map = np.eye(sites, dtype=int) - matrix @ matrix
    difference = clock @ form_map @ position.T - position @ form_map.T @ clock.T
    if np.any(difference % prime):
        return False
    space = span_vectors(supported_labels, prime)
    shifts, clocks = np.hsplit(space, 2)
    stationary = np.all(coordinate_map(space) == space, axis=1)
    kernel = space[np.all(shifts == 0, axis=1) & stationary]
    allowed = labels[np.all((labels @ kernel.T) % prime == 0, axis=1)]
    roots = np.exp(2j * np.pi * np.arange(prime) / prime)
    ratio = means[supported] / mapped[supported]
    return bool(np.any(np.all(np.abs(roots[(allowed @ supported_labels.T) % prime] - ratio)
                               < TOLERANCE, axis=1)))


def split_criterion(seed, matrix, prime, zero_sites):
    sites = len(matrix)
    if zero_sites in (0, sites):
        return single_sector_criterion(seed, matrix, prime, nilpotent=bool(zero_sites))
    fibers = seed.reshape(prime**zero_sites, prime**(sites-zero_sites))
    left, values, right = np.linalg.svd(fibers, full_matrices=False)
    if values[1] > TOLERANCE:
        return False
    return (
        single_sector_criterion(left[:, 0], matrix[:zero_sites, :zero_sites], prime, True)
        and single_sector_criterion(right[0], matrix[zero_sites:, zero_sites:], prime, False)
    )


def main():
    rng = np.random.default_rng(8914)
    tested = successful = 0
    for prime in (3, 5):
        grid = points(prime, 2)
        first, second = grid.T
        omega = np.exp(2j * np.pi / prime)
        generic = unit(rng.normal(size=prime) + 1j * rng.normal(size=prime))
        cases = [
            np.eye(prime**2)[0],
            unit(np.ones(prime**2)),
            unit(omega ** (first * second)),
            unit((first == second).astype(float)),
            unit(omega ** (first**2 + second**2)),
            np.kron(unit(np.ones(prime)), generic),
            np.kron(generic, np.eye(prime)[0]),
            unit(rng.normal(size=prime**2) + 1j * rng.normal(size=prime**2)),
        ]
        for matrix, zero_sites in (
            (np.array([[0, 1], [0, 0]]), 2),
            (np.array([[1, 1], [0, 1]]), 0),
            (np.diag([0, 1]), 1),
            (np.diag([0, -1]), 1),
        ):
            for seed in cases:
                result = split_criterion(seed, matrix, prime, zero_sites)
                assert result == common_support(seed, matrix, prime), (prime, matrix, seed)
                tested += 1
                successful += result

    prime = 3
    generic = unit([1, 0.5j, -0.3])
    odd = unit([0, 1, -1])
    flat = unit(np.ones(3))
    matrix = np.array([[0, 1, 0], [0, 0, 0], [0, 0, -1]])
    for seed in (
        np.kron(np.kron(flat, generic), odd),
        np.kron(np.kron(generic, np.eye(3)[0]), odd),
        np.kron(np.eye(9)[0], generic),
        unit(rng.normal(size=27) + 1j * rng.normal(size=27)),
    ):
        result = split_criterion(seed, matrix, prime, 2)
        assert result == common_support(seed, matrix, prime)
        tested += 1
        successful += result
    print(f"{tested} exact-structure comparisons with direct support intersection; "
          f"{successful} extendible cases passed")


def entropy(state):
    probabilities = np.linalg.eigvalsh(state)
    probabilities = probabilities[probabilities > 1e-11]
    return -np.dot(probabilities, np.log2(probabilities))


def check_directional_example():
    prime = 5
    coefficient = np.diag([1, -1])
    positions = points(prime, 2)
    d = len(positions)
    seed = np.zeros(d, dtype=complex)
    seed[0] = 1 / np.sqrt(2)
    seed[prime + 1] = seed[2 * prime - 1] = 0.5
    conjugate = np.eye(2, dtype=int) - coefficient
    purification = np.zeros((d, d, d), dtype=complex)
    for j, position in enumerate(positions):
        for r, gauge in enumerate(positions):
            alice = tuple((position + conjugate @ gauge) % prime)
            bob = tuple((position - coefficient @ gauge) % prime)
            a, b = alice[0] * prime + alice[1], bob[0] * prime + bob[1]
            purification[a, b, r] = seed[j] / np.sqrt(d)
    np.testing.assert_allclose(purification, purification.transpose(0, 2, 1))

    # After the middle Fourier measurement and correction, keep its logical
    # qubit at Alice and use the original third-site relative position.
    receiver = np.zeros((2 * prime**2, 2 * prime**2), dtype=complex)
    for relative in range(prime):
        gauge_state = np.zeros((2, prime, prime), dtype=complex)
        gauge_state[0, 2 * relative % prime, relative] = 1 / np.sqrt(2)
        for sign in (1, -1):
            gauge_state[1, (sign + 2 * relative) % prime, (sign + relative) % prime] = 0.5
        wave = gauge_state.reshape(-1)
        receiver += np.outer(wave, wave.conj()) / prime
    basis = np.arange(2 * prime**2).reshape(2, prime, prime)
    for t in range(prime):
        retained = basis[:, :, [(t + 1) % prime, (t - 1) % prime]].ravel()
        branch = receiver[np.ix_(retained, retained)] / 2
        probability = np.trace(branch).real
        np.testing.assert_allclose(probability, 1 / prime)
        branch /= probability
        alice = np.einsum("abcb->ac", branch.reshape(2 * prime, 2, 2 * prime, 2))
        np.testing.assert_allclose(entropy(alice) - entropy(branch), 0.25)
    indices_bell = basis[1][np.ix_([1, prime - 1], [1, prime - 1])].ravel()
    bell_branch = receiver[np.ix_(indices_bell, indices_bell)]
    probability = np.trace(bell_branch)
    bell = unit([1, 0, 0, 1])
    np.testing.assert_allclose(probability, 1 / (2 * prime))
    np.testing.assert_allclose(bell_branch / probability, np.outer(bell, bell))
    print("Verified the singular example: Bob extension, reverse coherent information 1/4, Bell probability 1/10")


if __name__ == "__main__":
    main()

    check_directional_example()
