#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Reproduce scalar and anisotropic Weyl dilation and receiver spectra."""

from itertools import combinations, product

import numpy as np

TOLERANCE = 2e-9


def vector_indices(prime, sites):
    return np.array(list(product(range(prime), repeat=sites)), dtype=int)


def inverse_mod(matrix, prime):
    """Invert a square matrix by elimination over the prime field."""
    size = len(matrix)
    augmented = np.c_[np.array(matrix, dtype=int) % prime, np.eye(size, dtype=int)]
    for column in range(size):
        pivot = column + np.flatnonzero(augmented[column:, column])[0]
        augmented[[column, pivot]] = augmented[[pivot, column]]
        augmented[column] = augmented[column] * pow(int(augmented[column, column]), -1, prime) % prime
        for row in range(size):
            if row != column:
                augmented[row] = (augmented[row] - augmented[row, column] * augmented[column]) % prime
    return augmented[:, size:]


def dilate(matrix, prime, sites, slope):
    """Pull matrix entries back to the input difference, retaining their midpoint."""
    coordinates = vector_indices(prime, sites)
    half = pow(2, -1, prime)
    first = coordinates[:, None, :]
    second = coordinates[None, :, :]
    midpoint = (first + second) * half
    difference = first - second
    if np.ndim(slope) == 0:
        half_input_difference = difference * (half * pow(slope, -1, prime))
    else:
        half_input_difference = half * (difference @ inverse_mod(slope, prime).T)
    row = (midpoint + half_input_difference) % prime
    col = (midpoint - half_input_difference) % prime
    radix = prime ** np.arange(sites - 1, -1, -1)
    return matrix[row @ radix, col @ radix]


def projector(vector):
    vector = np.asarray(vector) / np.linalg.norm(vector)
    return np.outer(vector, vector.conj())


def is_positive(matrix):
    return np.linalg.eigvalsh(matrix)[0] >= -TOLERANCE


def check_prime_five_supports_and_phases():
    """Enumerate all supports and all fifth-root phases with fixed global phase."""
    prime = 5
    indices = np.arange(prime)
    quadratic = {
        tuple((a * indices**2 + b * indices) % prime)
        for a, b in product(range(prime), repeat=2)
    }
    roots = np.exp(2j * np.pi * indices / prime)
    tested = positive = 0
    for size in range(1, prime + 1):
        for support in combinations(range(prime), size):
            for tail in product(range(prime), repeat=size - 1):
                phases = (0,) + tail
                vector = np.zeros(prime, dtype=complex)
                vector[list(support)] = roots[list(phases)]
                state = projector(vector)
                stabilizer = size == 1 or (size == prime and phases in quadratic)
                for slope in (2, 3):
                    output = dilate(state, prime, 1, slope)
                    assert abs(np.trace(output) - 1) < TOLERANCE
                    assert abs(np.linalg.norm(output, "fro") - 1) < TOLERANCE
                    assert is_positive(output) == stabilizer
                    positive += int(stabilizer)
                    tested += 1
    assert tested == 3110 and positive == 60
    print(f"Prime five: {tested} support/phase-and-slope checks, {positive} PSD cases")


def check_multisite_affine_supports():
    prime, sites = 5, 2
    coordinates = vector_indices(prime, sites)
    roots = np.exp(2j * np.pi * np.arange(prime) / prime)
    origin = np.array([1, 3])
    direction = np.array([2, 1])
    parameter = np.arange(prime)
    line = (origin[None, :] + parameter[:, None] * direction[None, :]) % prime
    line_index = line @ np.array([prime, 1])
    affine_chirp = np.zeros(prime**sites, dtype=complex)
    affine_chirp[line_index] = roots[(3 * parameter**2 + parameter) % prime]
    affine_cubic = affine_chirp.copy()
    affine_cubic[line_index] *= roots[(parameter**3) % prime]
    affine_unequal = affine_chirp.copy()
    affine_unequal[line_index[0]] *= 1.2
    nonaffine = affine_chirp.copy()
    nonaffine[line_index[0]] = 0
    x, y = coordinates.T
    full_chirp = roots[(2 * x**2 + x * y + y**2 + 2 * y) % prime]
    full_nonquadratic = full_chirp * roots[(x * y**2) % prime]
    for vector, stabilizer in (
        (affine_chirp, True),
        (affine_cubic, False),
        (affine_unequal, False),
        (nonaffine, False),
        (full_chirp, True),
        (full_nonquadratic, False),
    ):
        state = projector(vector)
        for slope in (2, 3):
            assert is_positive(dilate(state, prime, sites, slope)) == stabilizer
    print("Prime-five two-site tests cover shifted affine, nonaffine, and full supports")


def weyl(prime, x, z):
    indices = np.arange(prime)
    phase = np.exp(2j * np.pi * ((z * indices + x * z * pow(2, -1, prime)) % prime) / prime)
    return np.roll(np.diag(phase), x, axis=0)


def receiver_map(prime, slope):
    lam = ((slope - 1) * pow(2, -1, prime)) % prime
    labels = list(product(range(prime), repeat=2))
    helper = np.array([weyl(prime, x, z) for x, z in labels])
    receiver = np.array(
        [np.kron(weyl(prime, x, lam * z), weyl(prime, x, -(lam + 1) * z)) for x, z in labels]
    )

    def apply(state):
        coefficients = np.einsum("ij,lji->l", state, helper)
        return np.einsum("l,lij->ij", coefficients, receiver) / prime**2

    return apply


def check_receiver_output():
    prime = 5
    indices = np.arange(prime)
    roots = np.exp(2j * np.pi * indices / prime)
    for slope in (2, 3):
        apply = receiver_map(prime, slope)
        for vector in [np.eye(prime)[1], roots[indices**3 % prime], roots[(indices**3 + indices) % prime]]:
            state = projector(vector)
            receiver = apply(state)
            receiver_eigenvalues = np.linalg.eigvalsh(receiver)
            assert np.allclose(receiver_eigenvalues, [0] * 20 + [0.2] * 5, atol=TOLERANCE)
            tensor = receiver.reshape(prime, prime, prime, prime)
            assert np.allclose(np.einsum("abcb->ac", tensor), np.eye(prime) / prime, atol=TOLERANCE)
            assert np.allclose(np.einsum("abad->bd", tensor), np.eye(prime) / prime, atol=TOLERANCE)
            transposed = tensor.transpose(0, 3, 2, 1).reshape(prime**2, prime**2)
            dilation = dilate(state, prime, 1, slope)
            assert np.allclose(
                np.linalg.eigvalsh(transposed),
                np.repeat(np.linalg.eigvalsh(dilation) / prime, prime),
                atol=TOLERANCE,
            )
    print("Dense receiver tests verify rank five, maximal marginals, and the PT spectrum")


def check_anisotropic_phase_forms():
    """Check exact predicted trace norms for all quadratic forms at two slopes."""
    prime, sites = 5, 2
    coordinates = vector_indices(prime, sites)
    roots = np.exp(2j * np.pi * np.arange(prime) / prime)
    half = pow(2, -1, prime)
    identity = np.eye(sites, dtype=int)
    for slope in (np.diag([2, 3]), np.array([[2, 1], [0, 2]])):
        inv = inverse_mod(slope, prime)
        assert np.array_equal(slope @ inv % prime, identity)
        for a, b, c in product(range(prime), repeat=3):
            hessian = np.array([[a, b], [b, c]])
            phase = half * np.einsum("ij,jk,ik->i", coordinates, hessian, coordinates)
            state = projector(roots[phase % prime])
            eigenvalues = np.linalg.eigvalsh(dilate(state, prime, sites, slope))
            skew = (hessian @ inv - inv.T @ hessian) % prime
            norm = prime if np.any(skew) else 1
            assert abs(np.sum(np.abs(eigenvalues)) - norm) < TOLERANCE
            assert (eigenvalues[0] >= -TOLERANCE) == (norm == 1)
    print("Anisotropic slopes: checked all 125 quadratic forms at two matrices")


def anisotropic_receiver(state, prime, slope):
    """Direct receiver map using monomial Weyl factors, with no ABC matrix."""
    dimension = len(state)
    sites = len(slope)
    coordinates = vector_indices(prime, sites)
    radix = prime ** np.arange(sites - 1, -1, -1)
    roots = np.exp(2j * np.pi * np.arange(prime) / prime)
    half = pow(2, -1, prime)
    identity = np.eye(sites, dtype=int)
    m = (slope.T - identity) * half % prime
    result = np.zeros((dimension**2, dimension**2), dtype=complex)
    indices = np.arange(dimension)
    columns = dimension * indices[:, None] + indices[None, :]
    for x in coordinates:
        translated = (coordinates + x) % prime @ radix
        rows = dimension * translated[:, None] + translated[None, :]
        for z in coordinates:
            helper_phases = roots[((coordinates + x * half) @ z) % prime]
            coefficient = np.dot(helper_phases, state[indices, translated])
            alice = roots[((coordinates + x * half) @ (m @ z)) % prime]
            bob = roots[((coordinates + x * half) @ (-(identity + m) @ z)) % prime]
            result[rows, columns] += coefficient * alice[:, None] * bob[None, :]
    return result / dimension**2


def check_anisotropic_receiver():
    prime, sites = 5, 2
    dimension = prime**sites
    slope = np.diag([2, 3])
    x, y = vector_indices(prime, sites).T
    roots = np.exp(2j * np.pi * np.arange(prime) / prime)
    for vector, norm in (
        (roots[(x * y) % prime], 5),                   # Entangled quadratic chirp.
        (roots[(x**2 + y**2) % prime], 1),              # Product quadratic chirp.
        ((y == x).astype(float), 5),                    # Noninvariant affine line.
        ((y == 1) * roots[(x**2) % prime], 1),          # Invariant affine line.
    ):
        state = projector(vector)
        receiver = anisotropic_receiver(state, prime, slope)
        expected_state = [0] * (dimension**2 - dimension) + [1 / dimension] * dimension
        assert np.allclose(np.linalg.eigvalsh(receiver), expected_state, atol=TOLERANCE)
        tensor = receiver.reshape(dimension, dimension, dimension, dimension)
        marginal = np.eye(dimension) / dimension
        assert np.allclose(np.einsum("abcb->ac", tensor), marginal, atol=TOLERANCE)
        assert np.allclose(np.einsum("abad->bd", tensor), marginal, atol=TOLERANCE)
        transposed = tensor.transpose(0, 3, 2, 1).reshape(dimension**2, dimension**2)
        block_eigenvalues = np.linalg.eigvalsh(dilate(state, prime, sites, slope))
        assert abs(np.sum(np.abs(block_eigenvalues)) - norm) < TOLERANCE
        assert np.allclose(
            np.linalg.eigvalsh(transposed),
            np.repeat(block_eigenvalues / dimension, dimension),
            atol=TOLERANCE,
        )
    print("The 625-by-625 receiver outputs match predicted spectra, ranks, and marginal states")


def check_mixed_support_and_phase_contributions():
    """Check a noninvariant support with a nonzero skew form on its intersection."""
    prime, sites = 5, 4
    dimension = prime**sites
    slope = np.diag([2, 3, 2, 3])
    x, y, z, w = vector_indices(prime, sites).T
    roots = np.exp(2j * np.pi * np.arange(prime) / prime)
    for phase, exponent in ((np.ones(dimension), 1), (roots[(x * y) % prime], 2)):
        state = projector((z == w) * phase)
        spectrum = np.linalg.eigvalsh(dilate(state, prime, sites, slope))
        positive = (prime ** (2 * exponent) + prime**exponent) // 2
        negative = (prime ** (2 * exponent) - prime**exponent) // 2
        zeros = dimension - positive - negative
        unit = 1 / prime**exponent
        expected = [-unit] * negative + [0] * zeros + [unit] * positive
        assert np.allclose(spectrum, expected, atol=TOLERANCE)
    print("Verified joint support/phase spectrum on a noninvariant three-plane in four sites")


def check_nonsymmetric_receiver_slope():
    prime, sites = 5, 2
    dimension = prime**sites
    slope = np.array([[2, 1], [0, 2]])
    x, y = vector_indices(prime, sites).T
    roots = np.exp(2j * np.pi * np.arange(prime) / prime)
    # Both a quadratic chirp and a seeded generic vector test orientation.
    rng = np.random.default_rng(341)
    generic = rng.normal(size=dimension) + 1j * rng.normal(size=dimension)
    for vector in (roots[((x**2 + y**2) * pow(2, -1, prime)) % prime], generic):
        state = projector(vector)
        receiver = anisotropic_receiver(state, prime, slope)
        transposed = receiver.reshape((dimension,) * 4).transpose(0, 3, 2, 1)
        expected = np.repeat(
            np.linalg.eigvalsh(dilate(state, prime, sites, slope)) / dimension, dimension
        )
        assert np.allclose(
            np.linalg.eigvalsh(transposed.reshape(dimension**2, dimension**2)),
            expected,
            atol=TOLERANCE,
        )
    print("Verified physical spectrum for a nonsymmetric slope and a generic pure effect")


if __name__ == "__main__":
    check_prime_five_supports_and_phases()
    check_multisite_affine_supports()
    check_receiver_output()
    check_anisotropic_phase_forms()
    check_anisotropic_receiver()
    check_nonsymmetric_receiver_slope()
    check_mixed_support_and_phase_contributions()
