#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Independently reproduce singular Weyl receiver spectra and pure PPT checks."""

from itertools import product

import numpy as np

TOL = 2e-9


def grid(prime, n):
    return np.array(list(product(range(prime), repeat=n)), dtype=int)


def powers(prime, n):
    return prime ** np.arange(n - 1, -1, -1)


def projector(vector):
    vector = vector.astype(complex) / np.linalg.norm(vector)
    return np.outer(vector, vector.conj())


def receiver_from_weyls(seed, slope, prime):
    """Use the conditioned Weyl sum without assembling the tripartite state."""
    n = len(slope)
    coordinates = grid(prime, n)
    dimension = len(coordinates)
    indices = np.arange(dimension)
    positional = powers(prime, n)
    clock_a = (slope.T - np.eye(n, dtype=int)) * pow(2, -1, prime)
    clock_b = -(np.eye(n, dtype=int) + clock_a)
    root = np.exp(2j * np.pi / prime)
    answer = np.zeros((dimension**2, dimension**2), dtype=complex)
    columns = dimension * indices[:, None] + indices[None, :]
    for x in coordinates:
        translated = (coordinates + x) % prime @ positional
        rows = dimension * translated[:, None] + translated[None, :]
        midpoints = (coordinates + x * pow(2, -1, prime)) % prime
        for z in coordinates:
            helper = np.sum(seed[indices, translated] * root ** ((midpoints @ z) % prime))
            alice = root ** ((midpoints @ (clock_a @ z)) % prime)
            bob = root ** ((midpoints @ (clock_b @ z)) % prime)
            answer[rows, columns] += helper * alice[:, None] * bob[None, :]
    return answer / dimension**2


def midpoint_block(seed, slope, prime, center):
    """Receiver block indexed by the negative of the Alice position."""
    n = len(slope)
    coordinates = grid(prime, n)
    half = pow(2, -1, prime)
    radix = powers(prime, n)
    midpoints = (coordinates[:, None, :] + coordinates[None, :, :]) * half
    deltas = (coordinates[:, None, :] - coordinates[None, :, :]) * half
    image_midpoints = center + midpoints @ slope.T
    rows = (image_midpoints + deltas) % prime @ radix
    columns = (image_midpoints - deltas) % prime @ radix
    return seed[rows, columns]


def pt_direct_checks():
    rng = np.random.default_rng(35271)
    examples = [
        (3, np.zeros((2, 2), dtype=int)),
        (3, np.array([[0, 1], [0, 0]])),
        (3, np.array([[0, 1, 0], [0, 0, 0], [0, 0, 1]])),
        (3, np.diag([0, 1, -1])),
        (5, np.diag([0, 2])),
    ]
    for prime, slope in examples:
        n = len(slope)
        dimension = prime**n
        coordinates = grid(prime, n)
        axis_indices = (-coordinates % prime) @ powers(prime, n)
        multiplier = (np.eye(n, dtype=int) + slope) * pow(2, -1, prime)
        for rank in (1, 3):
            sample = rng.normal(size=(dimension, rank)) + 1j * rng.normal(size=(dimension, rank))
            seed = sample @ sample.conj().T
            seed /= np.trace(seed)
            receiver = receiver_from_weyls(seed, slope, prime)
            receiver_pt = receiver.reshape((dimension,) * 4).transpose(0, 3, 2, 1)
            receiver_pt = receiver_pt.reshape(dimension**2, dimension**2)
            reconstructed = np.zeros_like(receiver_pt)
            for total in coordinates:
                bob_indices = (coordinates + total) % prime @ powers(prime, n)
                positions = dimension * axis_indices + bob_indices
                block = midpoint_block(seed, slope, prime, multiplier @ total)
                reconstructed[np.ix_(positions, positions)] = block / dimension
            np.testing.assert_allclose(receiver_pt, reconstructed, atol=TOL)
    print("Verified receiver PT blocks for 10 seeded pure and mixed cases, including zero, Jordan, sign and regular slopes")


def weyl_coefficients(seed, prime, sites):
    coordinates = grid(prime, sites)
    dimension = len(coordinates)
    radix = powers(prime, sites)
    indices = np.arange(dimension)
    root = np.exp(2j * np.pi / prime)
    output = {}
    for x in coordinates:
        translated = (coordinates + x) % prime @ radix
        phase = root ** (((coordinates + x * pow(2, -1, prime)) @ coordinates.T) % prime)
        coefficients = seed[indices, translated] @ phase
        for z, value in zip(coordinates, coefficients):
            output[tuple(np.r_[x, z])] = value
    return output


def stabilizer_and_compatible(seed, prime, slope):
    n = len(slope)
    coefficients = weyl_coefficients(seed, prime, n)
    exact = {label for label, value in coefficients.items() if abs(abs(value) - 1) < TOL}
    if len(exact) != prime**n:
        return False
    for label in exact:
        x, z = np.array(label[:n]), np.array(label[n:])
        mapped = tuple(np.r_[slope @ x, slope.T @ z] % prime)
        if mapped not in exact:
            return False
    return True


def weyl_defect(seed, prime, slope):
    sites = len(slope)
    coefficients = weyl_coefficients(seed, prime, sites)
    identity = np.eye(sites, dtype=int)
    plus = (identity + slope) * pow(2, -1, prime)
    minus = (identity - slope) * pow(2, -1, prime)
    defects = []
    for label, value in coefficients.items():
        x, z = np.array(label[:sites]), np.array(label[sites:])
        first = tuple(np.r_[plus @ x, plus.T @ z] % prime)
        second = tuple(np.r_[minus @ x, minus.T @ z] % prime)
        defects.append(abs(value - coefficients[first] * coefficients[second]))
    return max(defects)


def weyl_fixed_point(seed, prime, slope):
    return weyl_defect(seed, prime, slope) <= TOL


def distinct_midpoint_blocks(seed, slope, prime):
    n = len(slope)
    coordinates = grid(prime, n)
    center_reps = {}
    image = (coordinates @ slope.T) % prime
    center_map = (np.eye(n, dtype=int) + slope) * pow(2, -1, prime)
    for total in coordinates:
        center = total @ center_map.T % prime
        key = min(map(tuple, (image + center) % prime))
        center_reps[key] = center
    return [midpoint_block(seed, slope, prime, center) for center in center_reps.values()]


def pt_norm_and_min(seed, slope, prime):
    spectra = [np.linalg.eigvalsh(block) for block in distinct_midpoint_blocks(seed, slope, prime)]
    return sum(np.abs(values).sum() for values in spectra) / len(spectra), min(x[0] for x in spectra)


def two_qutrit_stabilizers():
    prime = 3
    coordinates = grid(prime, 2)
    root = np.exp(2j * np.pi / prime)
    for pos in range(prime**2):
        yield np.eye(prime**2)[pos]
    directions = [(1, 0), (1, 1), (1, 2), (0, 1)]
    axis = np.arange(prime)
    for direction in directions:
        complement = np.array((0, 1) if direction[0] else (1, 0))
        for offset, quad, linear in product(range(prime), repeat=3):
            support = (offset * complement + axis[:, None] * direction) % prime @ powers(prime, 2)
            vector = np.zeros(prime**2, dtype=complex)
            vector[support] = root ** ((quad * axis**2 + linear * axis) % prime)
            yield vector
    x, y = coordinates.T
    for a, b, c, u, v in product(range(prime), repeat=5):
        yield root ** ((a * x**2 + b * x * y + c * y**2 + u * x + v * y) % prime)


def rigidity_checks():
    prime = 3
    rng = np.random.default_rng(73599)
    seeds = [projector(state) for state in two_qutrit_stabilizers()]
    assert len(seeds) == 360
    generic = []
    for support_size in range(2, 10):
        for _ in range(8):
            support = rng.choice(9, size=support_size, replace=False)
            vector = np.zeros(9, dtype=complex)
            vector[support] = rng.normal(size=support_size) + 1j * rng.normal(size=support_size)
            generic.append(projector(vector))
    for slope in (np.zeros((2, 2), dtype=int), np.array([[0, 1], [0, 0]])):
        positive = 0
        for seed in seeds + generic:
            expected = stabilizer_and_compatible(seed, prime, slope)
            _, minimum = pt_norm_and_min(seed, slope, prime)
            observed = minimum >= -TOL
            assert observed == expected
            assert weyl_fixed_point(seed, prime, slope) == observed
            positive += observed
        print(f"Slope {slope.tolist()}: checked 360 stabilizers and 64 generic inputs; {positive} PPT")


def worked_example():
    slope = np.array([[0, 1], [0, 0]])
    prime = 3
    x, y = grid(prime, 2).T
    fixed_line = projector((y == 0).astype(float))
    moving_line = projector((x == 0).astype(float))
    fixed_norm, _ = pt_norm_and_min(fixed_line, slope, prime)
    moving_norm, _ = pt_norm_and_min(moving_line, slope, prime)
    np.testing.assert_allclose([fixed_norm, moving_norm], [1, 3], atol=TOL)
    print("Nilpotent qutrit example: fixed and moving coordinate lines give PT trace norms 1 and 3")


def projection_checks():
    rng = np.random.default_rng(5835)
    examples = [
        (3, np.diag([0, 1, -1])),
        (3, np.array([[0, 1, 0, 0], [0, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, -1]])),
        (5, np.diag([0, 1, 2])),
        (3, np.array([[0, 1, 0], [0, 0, 1], [0, 0, 0]])),
    ]
    for prime, slope in examples:
        dimension = prime ** len(slope)
        for _ in range(5):
            seed = projector(rng.normal(size=dimension) + 1j * rng.normal(size=dimension))
            blocks = distinct_midpoint_blocks(seed, slope, prime)
            eigenvalues = [np.linalg.eigvalsh(block) for block in blocks]
            assert max(np.max(np.abs(values)) for values in eigenvalues) <= 1 + TOL
            negativity = -sum(np.minimum(values, 0).sum() for values in eigenvalues) / len(blocks)
            assert weyl_defect(seed, prime, slope) <= 4 * negativity + TOL
            np.testing.assert_allclose(
                sum(np.linalg.norm(block)**2 for block in blocks),
                sum(np.trace(block) for block in blocks),
                atol=TOL,
            )

    prime = 3
    slope = np.diag([0, 1, -1])
    basis = np.eye(prime)
    stable, arbitrary_plus, arbitrary_minus = basis[1], np.array([1, 1j, 2]), np.array([1, -1, 0])
    compatible = np.kron(np.kron(stable, arbitrary_plus), arbitrary_minus)
    blocks = distinct_midpoint_blocks(projector(compatible), slope, prime)
    for block in blocks:
        np.testing.assert_allclose(block @ block, block, atol=TOL)
    assert weyl_fixed_point(projector(compatible), prime, slope)
    bell = np.eye(prime).ravel() / np.sqrt(prime)
    across_zero = projector(np.kron(bell, arbitrary_minus))
    across_signs = projector(np.kron(stable, bell))
    for seed in (across_zero, across_signs):
        assert pt_norm_and_min(seed, slope, prime)[1] < -TOL
        assert not weyl_fixed_point(seed, prime, slope)
    print("Checked contraction, projection, the Weyl-defect negativity bound, and both nonzero sign sectors")


def mixed_primary_fixed_point_checks():
    prime = 3
    slope = np.array([[0, 1, 0, 0], [0, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, -1]])
    x, y = grid(prime, 2).T
    regular_atoms = ((y == 0).astype(float), (x == 0).astype(float))
    arbitrary_plus, arbitrary_minus = np.array([1, 1j, 2]), np.array([1, -1, 0])
    for expected, atom in zip((True, False), regular_atoms):
        seed = projector(np.kron(np.kron(atom, arbitrary_plus), arbitrary_minus))
        norm, minimum = pt_norm_and_min(seed, slope, prime)
        assert (minimum >= -TOL) == weyl_fixed_point(seed, prime, slope) == expected
        np.testing.assert_allclose(norm, 1 if expected else prime, atol=TOL)
    bell = np.eye(prime).ravel() / np.sqrt(prime)
    seed = projector(np.kron(regular_atoms[0], bell))
    norm, minimum = pt_norm_and_min(seed, slope, prime)
    assert minimum < -TOL and not weyl_fixed_point(seed, prime, slope)
    np.testing.assert_allclose(norm, prime, atol=TOL)
    print("Verified exact Weyl fixed-point behavior for nilpotent and opposite-sign sectors together")


if __name__ == "__main__":
    pt_direct_checks()
    rigidity_checks()
    worked_example()
    projection_checks()
    mixed_primary_fixed_point_checks()
