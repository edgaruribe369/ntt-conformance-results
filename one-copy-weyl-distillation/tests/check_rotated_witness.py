#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Validate rotated two-level distillation witnesses in odd-prime Weyl assistance."""

from itertools import product

import numpy as np


ATOL = 1e-10


def coordinates(prime, sites):
    return np.array(list(product(range(prime), repeat=sites)), dtype=int).reshape(
        prime**sites, sites
    )


def labels(prime, sites):
    return coordinates(prime, 2 * sites)


def indices(points, prime):
    return points % prime @ (prime ** np.arange(points.shape[-1] - 1, -1, -1))


def weyl(prime, sites, vector):
    points = coordinates(prime, sites)
    position, clock = vector[:sites], vector[sites:]
    phase = np.exp(
        2j * np.pi / prime * ((points + pow(2, -1, prime) * position) @ clock % prime)
    )
    matrix = np.zeros((len(points), len(points)), dtype=complex)
    matrix[indices(points + position, prime), np.arange(len(points))] = phase
    return matrix


def characteristic(vector, state, points, prime):
    sites = points.shape[1]
    x, z = vector[:sites], vector[sites:]
    phase = np.exp(
        2j * np.pi / prime * ((points + pow(2, -1, prime) * x) @ z % prime)
    )
    return np.sum(state[indices(points + x, prime)].conj() * phase * state)


def companion_jordan(blocks):
    size = sum(length for _, length in blocks)
    matrix = np.zeros((size, size), dtype=int)
    start = 0
    for eigenvalue, length in blocks:
        for offset in range(length):
            matrix[start + offset, start + offset] = eigenvalue
            if offset:
                matrix[start + offset, start + offset - 1] = 1
        start += length
    return matrix


def local_ring_quotient(numerator, denominator, prime):
    """Return a polynomial a with a*denominator=numerator modulo t**size."""
    size = len(numerator)
    if not np.any(denominator):
        assert not np.any(numerator)
        return np.zeros((size, size), dtype=int)
    first = int(np.flatnonzero(denominator)[0])
    assert not np.any(numerator[:first])
    coefficients = np.zeros(size, dtype=int)
    inverse = pow(int(denominator[first]), -1, prime)
    for offset in range(size - first):
        prior = sum(
            coefficients[j] * denominator[first + offset - j] for j in range(offset)
        )
        coefficients[offset] = (numerator[first + offset] - prior) * inverse % prime
    return np.array(
        [[coefficients[i - j] if i >= j else 0 for j in range(size)] for i in range(size)]
    )


def clock_rotation(blocks, vector, prime):
    """Construct a commuting symplectic rotation and its exact helper Clifford."""
    sites = len(vector) // 2
    symplectic = np.eye(2 * sites, dtype=int)
    start = 0
    helper = np.ones((1, 1), dtype=complex)
    root = np.exp(2j * np.pi / prime)
    half = pow(2, -1, prime)
    for _, length in blocks:
        eye = np.eye(length, dtype=int)
        zero = np.zeros_like(eye)
        frobenius = eye[::-1]
        selected = np.r_[np.arange(start, start + length),
                         sites + np.arange(start, start + length)]
        local = vector[selected]
        position, clock = local[:length], local[length:]
        polynomial_clock = frobenius @ clock
        points = coordinates(prime, length)
        fourier = root ** ((points @ frobenius @ points.T) % prime) / np.sqrt(len(points))
        rotate = np.eye(2 * length, dtype=int)
        unitary = np.eye(len(points), dtype=complex)
        position_order = next((i for i, value in enumerate(position) if value), length)
        clock_order = next((i for i, value in enumerate(polynomial_clock) if value), length)
        if position_order < clock_order:
            rotate = np.block([[zero, -frobenius], [frobenius, zero]])
            unitary = fourier
            position, polynomial_clock = -polynomial_clock % prime, position
        multiplier = local_ring_quotient(position, polynomial_clock, prime)
        hessian = frobenius @ multiplier % prime
        np.testing.assert_array_equal(hessian, hessian.T)
        exponents = half * np.einsum("as,st,at->a", points, hessian, points) % prime
        shear_u = (fourier * root**exponents) @ fourier.conj().T
        shear = np.block([[eye, -multiplier @ frobenius], [zero, eye]])
        symplectic[np.ix_(selected, selected)] = shear @ rotate % prime
        helper = np.kron(helper, shear_u @ unitary)
        start += length
    assert not np.any((symplectic @ vector % prime)[:sites])
    return symplectic, helper


def flag_label_maps(blocks, transform, prime):
    """Quotient position kernels of the two opposite sign Weyl actions."""
    sites = len(transform)
    ends = np.cumsum([length for _, length in blocks]) - 1
    drop_a = {i for i, (eigenvalue, _) in zip(ends, blocks) if eigenvalue == 1}
    drop_b = {i for i, (eigenvalue, _) in zip(ends, blocks) if eigenvalue == -1}
    keep_a = [i for i in range(sites) if i not in drop_a]
    keep_b = [i for i in range(sites) if i not in drop_b]
    eye = np.eye(sites, dtype=int)
    zero = np.zeros_like(eye)
    m = pow(2, -1, prime) * (transform.T - eye) % prime
    pi_a = np.block([[eye, zero], [zero, m]])[keep_a + [sites + i for i in keep_a]]
    pi_b = np.block([[eye, zero], [zero, -eye - m]])[keep_b + [sites + i for i in keep_b]]
    return (keep_a, pi_a % prime), (keep_b, pi_b % prime)


def induced_map(label_map, symplectic, prime):
    """Find and test a linear quotient transform in canonical coordinates."""
    all_inputs = labels(prime, label_map.shape[1] // 2)
    image = all_inputs @ label_map.T % prime
    lifts = np.array([
        all_inputs[np.flatnonzero(np.all(image == column, axis=1))[0]]
        for column in np.eye(label_map.shape[0], dtype=int)
    ]).T
    induced = label_map @ symplectic @ lifts % prime
    np.testing.assert_array_equal(induced @ label_map % prime,
                                  label_map @ symplectic % prime)
    return induced


def clifford_from_map(symplectic, prime):
    """Construct an exact intertwiner from the commuting transformed clocks."""
    sites = len(symplectic) // 2
    dim = prime**sites
    all_zero = np.eye(dim, dtype=complex)
    shifts = []
    for i in range(sites):
        shifts.append(weyl(prime, sites, symplectic[:, i]))
        clock = weyl(prime, sites, symplectic[:, i + sites])
        projector = sum(np.linalg.matrix_power(clock, power) for power in range(prime))
        all_zero = all_zero @ (projector / prime)
    column_norms = np.linalg.norm(all_zero, axis=0)
    zero = all_zero[:, np.argmax(column_norms)] / np.max(column_norms)
    columns = []
    for position in coordinates(prime, sites):
        state = zero
        for power, shift in zip(position, shifts):
            state = np.linalg.matrix_power(shift, int(power)) @ state
        columns.append(state)
    return np.column_stack(columns)


def zero_flag_output(state, transform, prime, keep_a, keep_b):
    """Project both local Fourier flags to zero in the relative-position ensemble."""
    dim_a, dim_b = prime ** len(keep_a), prime ** len(keep_b)
    sites = len(transform)
    points = coordinates(prime, sites)
    half = pow(2, -1, prime)
    plus = half * (np.eye(sites, dtype=int) + transform)
    minus = plus - transform
    density = np.outer(state.conj(), state)
    receiver = np.zeros((dim_a * dim_b, dim_a * dim_b), dtype=complex)
    for relative in points:
        a_positions = (points + plus @ relative)[:, keep_a]
        b_positions = (points - minus @ relative)[:, keep_b]
        placement = dim_b * indices(a_positions, prime) + indices(b_positions, prime)
        assert len(np.unique(placement)) == len(points)
        receiver[np.ix_(placement, placement)] += density / len(points)
    return receiver


def maximum_violation(state, transform, prime):
    sites = len(transform)
    points = coordinates(prime, sites)
    plus = pow(2, -1, prime) * (np.eye(sites, dtype=int) + transform)
    minus = np.eye(sites, dtype=int) - plus
    first = (points @ plus.T)[:, None, :] + (points @ minus.T)[None, :, :]
    second = first.transpose((1, 0, 2))
    law = np.abs(state)**2
    preimage = law[:, None] * law[None, :]
    image = law[indices(first, prime)] * law[indices(second, prime)]
    return float(np.max(preimage - image))


def find_defect(state, transform, prime):
    sites = len(transform)
    points = coordinates(prime, sites)
    pmap = np.block([[transform, np.zeros_like(transform)],
                     [np.zeros_like(transform), transform.T]])
    plus = pow(2, -1, prime) * (np.eye(2 * sites, dtype=int) + pmap)
    minus = np.eye(2 * sites, dtype=int) - plus
    for vector in labels(prime, sites):
        raw = characteristic(vector, state, points, prime)
        product_moments = characteristic(plus @ vector % prime, state, points, prime)
        product_moments *= characteristic(minus @ vector % prime, state, points, prime)
        if abs(raw - product_moments) > 20 * ATOL:
            return vector
    raise AssertionError("Test seed unexpectedly has vanishing Weyl defects")


def run_case(blocks, phases, covariance):
    prime = 3
    transform = companion_jordan(blocks)
    sites = len(transform)
    points = coordinates(prime, sites)
    seed = np.exp(2j * np.pi / prime * (phases(points) % prime)) / np.sqrt(len(points))
    assert maximum_violation(seed, transform, prime) < ATOL
    vector = find_defect(seed, transform, prime)
    symplectic, helper = clock_rotation(blocks, vector, prime)
    rotated = helper @ seed
    mapped = symplectic @ vector % prime
    np.testing.assert_allclose(
        characteristic(vector, seed, points, prime),
        characteristic(mapped, rotated, points, prime),
        atol=ATOL,
    )
    violation = maximum_violation(rotated, transform, prime)
    assert violation > ATOL

    if covariance:
        a, b = flag_label_maps(blocks, transform, prime)
        local_a = clifford_from_map(induced_map(a[1], symplectic, prime), prime)
        local_b = clifford_from_map(induced_map(b[1], symplectic, prime), prime)
        receiver = zero_flag_output(seed, transform, prime, a[0], b[0])
        turned_receiver = zero_flag_output(rotated, transform, prime, a[0], b[0])
        local = np.kron(local_a, local_b)
        np.testing.assert_allclose(
            turned_receiver, local @ receiver @ local.conj().T, atol=ATOL
        )
    print(f"{blocks}: phase-only obstruction exposes a two-level defect {violation:.8f}")


def projected_bell(rotated, transform, first, second):
    prime = 3
    sites = len(transform)
    dimension = prime**sites
    plus = 2 * (np.eye(sites, dtype=int) + transform) % prime
    basis = list(product((first, second), repeat=2))
    projected = np.zeros((4, 4), dtype=complex)
    for row, (a, b) in enumerate(basis):
        relative = (a - b) % prime
        i = indices(a - plus @ relative, prime)
        for column, (c, d) in enumerate(basis):
            if np.array_equal((c - d) % prime, relative):
                j = indices(c - plus @ relative, prime)
                projected[row, column] = rotated[i].conjugate() * rotated[j] / dimension
    probability = np.trace(projected).real
    normalized = projected / probability
    np.testing.assert_allclose(np.diag(normalized), [0.5, 0, 0, 0.5], atol=ATOL)
    np.testing.assert_allclose(abs(normalized[0, 3]), 0.5, atol=ATOL)
    return probability


def paper_examples():
    prime = 3
    points = coordinates(prime, 3)
    transform = np.array([[1, 1, 0], [0, 1, 0], [0, 0, -1]])
    a, b, c = points.T
    omega = np.exp(2j * np.pi / prime)
    seed = omega ** (a * c) * ((b < 2) & (c < 2)) / np.sqrt(12)
    assert maximum_violation(seed, transform, prime) < ATOL
    support = points[np.abs(seed) > ATOL]
    for coefficient in (np.eye(3, dtype=int) + transform, np.eye(3, dtype=int) - transform):
        positions = support[:, None, :] + (points @ coefficient.T)[None, :, :]
        assert len(np.unique(positions.reshape(-1, 3) % prime, axis=0)) == 18
    plus_points = coordinates(prime, 2)
    reversed_fourier = omega ** (plus_points[:, ::-1] @ plus_points.T) / 3
    rotated = np.kron(reversed_fourier, np.eye(3)) @ seed
    np.testing.assert_allclose(
        rotated,
        (1 + omega**a) * ((b == -c % prime) & (c < 2)) / np.sqrt(12),
        atol=ATOL,
    )
    np.testing.assert_allclose(
        projected_bell(rotated, transform, np.array([0, 0, 0]), np.array([0, 2, 1])),
        2 / 81,
        atol=ATOL,
    )

    transform = companion_jordan([(0, 2), (1, 1), (-1, 1)])
    a, b, c, d = coordinates(prime, 4).T
    seed = omega ** (b * c + c * d) / 9
    assert maximum_violation(seed, transform, prime) < ATOL
    fourier = omega ** np.outer(np.arange(3), np.arange(3)) / np.sqrt(3)
    rotated = np.kron(np.eye(27), fourier) @ seed
    np.testing.assert_allclose(
        projected_bell(rotated, transform, np.zeros(4, dtype=int), np.array([0, 0, 1, 2])),
        2 / 2187,
        atol=ATOL,
    )
    print("Verified the paper's two exact Bell projection probabilities, 2/81 and 2/2187")


if __name__ == "__main__":
    run_case([(1, 1), (-1, 1)], lambda x: x[:, 0] * x[:, 1], True)
    run_case([(1, 2), (-1, 1)], lambda x: x[:, 0] * x[:, 2], True)
    run_case([(0, 1), (1, 1), (-1, 1)], lambda x: x[:, 0] * x[:, 1], True)
    run_case([(0, 2), (1, 1), (-1, 1)], lambda x: x[:, 1] * x[:, 2] + x[:, 2] * x[:, 3], False)

    paper_examples()
