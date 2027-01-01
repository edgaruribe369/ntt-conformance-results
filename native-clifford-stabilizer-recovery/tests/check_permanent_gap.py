#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check the permanent native Clifford obstruction in prime-power dimensions."""

from itertools import product

import numpy as np

from check_native_gap import subgroup, symplectic_form


def standard_target(prime, power, level):
    dimension, nu = prime**power, prime**level
    gap = dimension // nu
    psi = np.zeros((dimension, nu))
    for j, t in product(range(nu), range(gap)):
        psi[j + nu * t, j] = gap ** -0.5

    # Recovery preserves |b> and appends the appropriate |psi_j> on support.
    arbitrary = np.zeros((dimension**2, dimension))
    native = np.zeros_like(arbitrary)
    all_plus = np.ones(dimension) / np.sqrt(dimension)
    for b in range(dimension):
        j = b // gap if b % gap == 0 else 0
        arbitrary[b * dimension:(b + 1) * dimension, b] = psi[:, j]
        native[b * dimension:(b + 1) * dimension, b] = all_plus
    assert np.allclose(arbitrary.T @ arbitrary, np.eye(dimension))
    assert np.allclose(native.T @ native, np.eye(dimension))
    target_support = np.zeros((dimension**3, nu))
    for j in range(nu):
        b = gap * j
        a = (-b) % dimension
        begin = (dimension * a + b) * dimension
        target_support[begin:begin + dimension, j] = psi[:, j]

    def compressed_fidelity(isometry):
        output_vectors = np.zeros_like(target_support)
        for j in range(nu):
            b = gap * j
            a = (-b) % dimension
            begin = a * dimension**2
            output_vectors[begin:begin + dimension**2, j] = isometry[:, b]
        overlap = target_support.T @ output_vectors
        eigs = np.linalg.eigvalsh(overlap @ overlap.T)
        return (np.sqrt(np.maximum(eigs, 0)).sum() / nu) ** 2

    assert np.isclose(compressed_fidelity(arbitrary), 1)
    actual = compressed_fidelity(native)
    assert np.isclose(actual, 1 / nu)
    print(f"d={dimension}, nu={nu}: arbitrary exact, native |+> gives {actual:g}")


def stabilizer_groups(prime, power, level, copies, discarded, generator):
    dimension, nu = prime**power, prime**level
    gap = dimension // nu
    n = copies
    sites = 3 * n + discarded
    units = np.eye(2 * sites, dtype=np.int64)
    left_clocks = units[sites:sites+n]
    b_clocks = units[sites+n:sites+2*n]
    c_clocks = units[sites+2*n:sites+3*n]
    c_shifts = units[2*n:3*n]
    common = left_clocks + b_clocks
    # Check consistency of the target order and its commuting conditions.
    target_generators = np.concatenate([common, b_clocks - gap * c_clocks, nu * c_shifts])
    assert np.all((target_generators @ symplectic_form(sites) @ target_generators.T)
                  % dimension == 0)
    checks = left_clocks + gap * c_clocks
    target = subgroup(target_generators, [dimension] * (2 * n) + [gap] * n, dimension)
    assert len(target) == dimension ** (3*n) // nu**n

    # B,C input support is H on AB, plus pure stabilizer ancillas on C/E.
    labels = list(common) + list(nu * b_clocks)
    orders = [dimension] * n + [gap] * n
    for j in range(2*n, sites):
        if power % 2 == 0 and generator.integers(2):
            middle = prime**(power//2)
            labels += [middle * units[j], middle * units[j + sites]]
            orders += [middle, middle]
        else:
            labels.append(units[j + sites])
            orders.append(dimension)
    labels = np.array(labels)
    ranges = range(n, sites)  # Clifford gates act on B, C, E only.
    for _ in range(12 * (sites - n)):
        case = generator.integers(3)
        i = generator.choice(ranges)
        if case == 0:
            x = labels[:, i].copy()
            labels[:, i] = -labels[:, sites+i]
            labels[:, sites+i] = x
        elif case == 1:
            labels[:, sites+i] += labels[:, i]
        else:
            j = generator.choice([j for j in ranges if j != i])
            labels[:, j] += labels[:, i]
            labels[:, sites+i] -= labels[:, sites+j]
        labels %= dimension
    native = subgroup(labels, orders, dimension)
    removed_columns = list(range(3*n, sites)) + list(range(sites+3*n, 2*sites))
    recovered = native[np.all(native[:, removed_columns] == 0, axis=1)]
    recovered_set = set(map(tuple, recovered))
    for frequencies in product(range(nu), repeat=n):
        check = (np.array(frequencies) @ checks) % dimension
        # Any nontrivial Fourier witness is absent from the output group.
        assert (tuple(check) in recovered_set) == (not any(frequencies))

    target_set = set(map(tuple, target))
    overlap = len(target_set & recovered_set)
    commuting = np.all(
        (recovered @ symplectic_form(sites) @ target_generators.T) % dimension == 0, axis=1,
    ).sum()
    assert overlap**2 * nu**n <= len(target) * commuting


def check_native_samples():
    rng = np.random.default_rng(61203)
    cases = [(2, 2, 1, 1), (2, 3, 1, 1), (2, 3, 2, 1), (3, 2, 1, 1),
             (2, 2, 1, 2)]
    count = 0
    for prime, power, level, copies in cases:
        for discarded in range(2):
            for _ in range(18):
                stabilizer_groups(prime, power, level, copies, discarded, rng)
                count += 1
    print(f"Checked forbidden Fourier modes and fidelity bound on {count} native outputs")


def check_squarefree_preparation():
    """Evaluate Bell-sector compression in the CRT coordinates of d=6."""
    target_columns = np.zeros((36, 2))
    for binary, ternary in product(range(2), range(3)):
        a_index = ternary  # The two-dimensional A factor is fixed at zero.
        c_index = 3 * binary + ternary
        target_columns[6 * a_index + c_index, binary] = 1 / np.sqrt(3)
    rho_a = np.diag([1 / 3] * 3 + [0] * 3)
    product_state = np.eye(6)[0]
    entangled_state = (np.eye(6)[0] + np.eye(6)[4]) / np.sqrt(2)

    def fidelity(vector):
        sigma = np.kron(rho_a, np.outer(vector, vector))
        compressed = target_columns.T @ sigma @ target_columns
        return np.sqrt(np.maximum(0, np.linalg.eigvalsh(compressed))).sum() ** 2 / 2

    assert np.isclose(fidelity(product_state), 1 / 18)
    assert np.isclose(fidelity(entangled_state), 1 / 9)
    print("Squarefree d=6 Bell compression gives fidelities 1/18 and 1/9")


if __name__ == "__main__":
    for case in [(2, 2, 1), (2, 3, 1), (2, 3, 2), (3, 2, 1)]:
        standard_target(*case)
    check_native_samples()
    check_squarefree_preparation()
