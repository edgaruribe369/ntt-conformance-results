#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Verify cyclic-square native recovery with finite labels and dense channels."""

from itertools import product
from math import prod

import numpy as np


def symplectic_form(sites):
    identity = np.eye(sites, dtype=np.int64)
    zero = np.zeros_like(identity)
    return np.block([[zero, identity], [-identity, zero]])


def gadget_labels():
    """Rows are the X images (B,C,E), then the Z images."""
    return np.array([
        [1, 1, 0, 0, 0, 1],
        [1, 1, 0, 0, 0, 0],
        [0, 0, 0, 1, -1, 0],
        [0, 0, -1, -1, 1, 0],
        [0, 0, 1, 1, 0, 0],
        [-1, 0, 0, 0, 0, -1],
    ], dtype=np.int64)


def basis_coordinates(dimension, sites):
    return np.array(list(product(range(dimension), repeat=sites)))


def weyl_action(labels, vector, dimension, coordinates):
    """Apply a tensor product of X^x Z^z with its d-order phase."""
    sites = len(labels) // 2
    shift, clock = np.split(labels, 2)
    # (X^x Z^z)^d has phase (-1)^{(d-1)x·z}.
    phase = np.exp(1j * np.pi * (
        2 * (coordinates @ clock) - (dimension - 1) * (shift @ clock)
    ) / dimension)
    new_positions = (coordinates + shift) % dimension
    index = np.ravel_multi_index(new_positions.T, (dimension,) * sites)
    result = np.empty_like(vector, dtype=np.complex128)
    result[index] = phase * vector
    return result


def common_plus_vector(labels, dimension, coordinates):
    generator = np.random.default_rng(3181)
    vector = generator.normal(size=len(coordinates)) + 1j * generator.normal(
        size=len(coordinates))
    for label in labels:
        orbit = [vector]
        for _ in range(dimension - 1):
            orbit.append(weyl_action(label, orbit[-1], dimension, coordinates))
        vector = sum(orbit) / dimension
    norm = np.linalg.norm(vector)
    assert norm > 1e-8
    return vector / norm


def exact_target_basis(h):
    dimension = h * h
    basis = np.zeros((dimension**2, dimension), dtype=np.complex128)
    for index, (b, c_offset) in enumerate(product(range(h), repeat=2)):
        c = b + h * c_offset
        for j in range(h):
            row = ((b + j * h) % dimension) * dimension + (c + j * h) % dimension
            basis[row, index] = 1 / np.sqrt(h)
    assert np.allclose(basis.conj().T @ basis, np.eye(dimension))
    return basis


def reduced_state(columns, dimension):
    # Columns represent V|input> for a maximally mixed d-dimensional input.
    matrices = columns.reshape(dimension**2, dimension, dimension)
    return np.einsum("bei,cei->bc", matrices, matrices.conj()) / dimension


def computational_ancilla_columns(h):
    """Apply swap, Bell preparation, then two controlled additions."""
    dimension = h * h
    matrices = np.zeros((dimension**2, dimension, dimension), dtype=np.complex128)
    for b, j in product(range(dimension), repeat=2):
        # Swap B to E and prepare Bell(B,C), then SUM B->E, then SUM E->B.
        output_E = (b + h * j) % dimension
        output_B = (j - h * output_E) % dimension
        out = output_B * dimension + j
        matrices[out, output_E, b] = 1 / np.sqrt(dimension)
    return matrices.reshape(dimension**3, dimension)


def squared_fidelity_against_projector(basis, output):
    compressed = basis.conj().T @ output @ basis
    eigs = np.linalg.eigvalsh(compressed)
    return np.sum(np.sqrt(eigs[eigs > 1e-11]))**2 / basis.shape[1]



def dense_channels(h):
    dimension = h * h
    coordinates = basis_coordinates(dimension, 3)
    symplectic = symplectic_form(3)
    matrix = gadget_labels()
    assert np.array_equal(matrix @ symplectic @ matrix.T, symplectic)
    zero = common_plus_vector(matrix[3:], dimension, coordinates)

    def image_of_original_label(values):
        vector = zero.copy()
        for exponent, label in zip(values, matrix[:3]):
            for _ in range(exponent):
                vector = weyl_action(label, vector, dimension, coordinates)
        return vector

    # Clifford isometry applied to |b> tensor |h Z> tensor |h Z>.
    columns = np.column_stack([
        sum(image_of_original_label([b, c * h, e * h])
            for c, e in product(range(h), repeat=2)) / h
        for b in range(dimension)
    ])
    assert np.allclose(columns.conj().T @ columns, np.eye(dimension), atol=1e-10)
    basis = exact_target_basis(h)
    target = basis @ basis.conj().T / dimension
    assert np.allclose(reduced_state(columns, dimension), target, atol=1e-10)
    assert np.allclose(
        np.trace(target.reshape(dimension, dimension, dimension, dimension), axis1=1, axis2=3),
        np.eye(dimension) / dimension,
    )

    simple_columns = computational_ancilla_columns(h)
    assert np.allclose(simple_columns.conj().T @ simple_columns, np.eye(dimension))
    assert np.allclose(reduced_state(simple_columns, dimension), target, atol=1e-10)

    # Env-free native SUM, with uniform ancilla: stabilized by X_B X_C.
    no_env = np.zeros((dimension**2, dimension), dtype=np.complex128)
    for b, c in product(range(dimension), repeat=2):
        no_env[((b + c) % dimension) * dimension + c, b] = 1 / np.sqrt(dimension)
    output = no_env @ no_env.conj().T / dimension
    fidelity = squared_fidelity_against_projector(basis, output)
    assert np.isclose(fidelity, 1 / dimension)
    if h == 2:
        two_copy_basis = np.kron(basis, basis)
        for q, blocks in enumerate([(output, output), (output, target), (target, target)]):
            combined = np.kron(*blocks)
            squared = squared_fidelity_against_projector(two_copy_basis, combined)
            assert np.isclose(squared, dimension ** (q - 2))
        print("d=4 two-copy explicit recoveries: q=0,1,2 achieve 1/16,1/4,1")
    print(f"d={dimension}: arbitrary isometry exact; native q=0 F={fidelity:g}; q=1 exact")


def subgroup(generators, orders, dimension):
    coeff = np.array(list(product(*(range(order) for order in orders))))
    return (coeff @ generators) % dimension


def target_labels(n, h):
    dimension = h * h
    identity = np.eye(n, dtype=np.int64)
    zero = np.zeros_like(identity)
    generators = h * np.block([[identity, identity, zero, zero],
                               [zero, zero, identity, -identity]])
    return subgroup(generators, [h] * (2 * n), dimension), generators


def transformed_random_stabilizer(n, q, h, generator):
    dimension = h * h
    sites = 2 * n + q
    ancillas = n + q
    basis = np.eye(2 * sites, dtype=np.int64)
    labels = []
    orders = []
    for i in range(n, sites):
        if generator.integers(2):
            labels.extend([h * basis[i], h * basis[i + sites]])
            orders.extend([h, h])
        else:
            labels.append(basis[i + sites].copy())
            orders.append(dimension)
    assert prod(orders) == dimension**ancillas
    matrix = np.array(labels)
    for _ in range(12 * sites):
        which = generator.integers(3)
        i = generator.integers(sites)
        if which == 0:
            x = matrix[:, i].copy()
            matrix[:, i] = -matrix[:, i + sites]
            matrix[:, i + sites] = x
        elif which == 1:
            matrix[:, i + sites] += matrix[:, i]
        else:
            j = generator.integers(sites - 1)
            j += j >= i
            matrix[:, j] += matrix[:, i]
            matrix[:, i + sites] -= matrix[:, j + sites]
        matrix %= dimension
    return subgroup(matrix, orders, dimension)


def restrict_to_output(group, n, q):
    sites = 2 * n + q
    keep = list(range(2 * n)) + list(range(sites, sites + 2 * n))
    drop = [i for i in range(2 * sites) if i not in keep]
    return group[np.all(group[:, drop] == 0, axis=1)][:, keep]


def fidelity_for_matching_signs(recovered, target, target_generators, h):
    dimension = h * h
    target_set = {tuple(label) for label in target}
    shared = sum(tuple(row) in target_set for row in recovered)
    centralizer = np.all(
        (recovered @ symplectic_form(len(recovered[0]) // 2) @ target_generators.T)
        % dimension == 0, axis=1,
    ).sum()
    return shared**2 / (len(target) * centralizer)


def random_label_checks():
    generator = np.random.default_rng(65196)
    checks = 0
    for (h, n) in [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (4, 1), (6, 1)]:
        target, target_generators = target_labels(n, h)
        for q in range(n + 1):
            for _ in range(24):
                group = transformed_random_stabilizer(n, q, h, generator)
                assert len(np.unique(group, axis=0)) == len(group)
                actual = restrict_to_output(group, n, q)
                fidelity = fidelity_for_matching_signs(actual, target, target_generators, h)
                assert fidelity <= h**(-2 * max(n - q, 0)) + 1e-12
                checks += 1
    print(f"Bounded {checks} random Clifford stabilizer outputs, including composite h")


def exhaustive_ququart_without_environment():
    target, target_generators = target_labels(1, 2)
    candidates = set()
    for label in product(range(4), repeat=4):
        vector = np.array(label)
        if np.any(vector % 2):
            candidates.add(tuple(sorted(tuple(a * vector % 4) for a in range(4))))
    form = symplectic_form(2)
    for v, w in product(product(range(2), repeat=4), repeat=2):
        a, b = np.array(v), np.array(w)
        if (a @ form @ b) % 2:
            candidates.add(tuple(sorted(tuple(row) for row in (2 * np.array(
                [[0] * 4, a, b, (a + b) % 2])))))
    assert len(candidates) == 140
    best = max(fidelity_for_matching_signs(np.array(group), target, target_generators, 2)
               for group in candidates)
    assert best == 0.25
    print("Exhausted all 140 possible env-free ququart label groups; optimum 1/4")


def base_digits(value, width, prime):
    digits = []
    for _ in range(width):
        digits.append(value % prime)
        value //= prime
    assert value == 0
    return digits


def base_index(digits, prime):
    return sum(x * prime**i for i, x in enumerate(digits))


def prime_route(prime, M, K, S, E, F, R):
    """Canonical Clifford routing of classical labels and mixed residual wires."""
    syndrome_wires = max(0, E - (K + S + F + R))
    copied = min(M, max(0, F - E))
    paired = min(S + R, max(0, F - E - copied))
    plus_centers = K - min(K, max(0, E - F))
    dimensions = (prime**K, prime**S, prime**F, prime**R, prime**syndrome_wires, prime**E)
    output_grams = np.zeros((prime**K, prime**F, prime**F))
    for j in range(prime**M):
        classical = base_digits(j, M, prime)
        isometry = np.zeros(dimensions)
        for inp in range(prime**E):
            incoming = base_digits(inp, E, prime)
            for bell_word in product(range(prime), repeat=paired):
                for plus_word in product(range(prime), repeat=plus_centers):
                    f_wires, residual = incoming[:F], incoming[F:]
                    k_wires, residual = residual[:K], residual[K:]
                    s_wires, residual = residual[:S], residual[S:]
                    r_wires, syndrome = residual[:R], residual[R:]
                    f_wires += classical[:copied] + list(bell_word)
                    f_wires += [0] * (F - len(f_wires))
                    k_wires += list(plus_word)
                    hidden_bell = min(S, paired)
                    s_wires += list(bell_word[:hidden_bell])
                    r_wires += list(bell_word[hidden_bell:])
                    indexes = [base_index(wires, prime) for wires in
                               (k_wires, s_wires, f_wires, r_wires, syndrome)]
                    isometry[tuple(indexes) + (inp,)] += prime ** (-(paired + plus_centers) / 2)
        stack = isometry.reshape(-1, prime**E)
        assert np.allclose(stack.T @ stack, np.eye(prime**E))
        # Fixed output stabilizers project onto syndrome zero, while K pinches.
        projected = isometry[:, :, :, :, 0, :]
        output_grams += np.einsum("ksfri,ksgri->kfg", projected, projected)
    values = np.linalg.eigvalsh(output_grams)
    score = np.sqrt(values[values > 1e-12]).sum()**2 / prime**(M + K + E + F)
    algebraic = prime**min(0, K + S + R + F - E, M + S + R + E - F)
    assert np.isclose(score, algebraic)


def prime_routes():
    examples = [
        (2, 1, 1, 1, 0, 2, 0),  # one copied and one Bell-generated output
        (3, 0, 1, 0, 2, 1, 0),  # extra input occupies the output center
        (2, 0, 1, 0, 2, 0, 0),  # input overflow occupies syndrome wire
        (3, 1, 1, 0, 0, 2, 0),  # output deficit leaves one pure wire
        (2, 0, 0, 1, 1, 3, 1),  # Bell partners use hidden and discarded wires
        (3, 1, 1, 1, 1, 1, 0),  # equal residual dimensions
    ]
    for args in examples:
        prime_route(*args)
    print("Six canonical prime routings attain the cap or the relevant rank bound")


if __name__ == "__main__":
    exhaustive_ququart_without_environment()
    for h in [2, 3, 4]:
        dense_channels(h)
    random_label_checks()
    prime_routes()
