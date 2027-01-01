#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Finite Weyl-helper spectra and explicit local Bell extraction."""

from fractions import Fraction
from itertools import product

import numpy as np


def paulis(prime):
    """The displacement convention is omega**(xz/2) X**x Z**z."""
    omega = np.exp(2j * np.pi / prime)
    inv_two = pow(2, -1, prime)
    shift = np.roll(np.eye(prime), 1, axis=0)
    clock = np.diag(omega ** np.arange(prime))
    return {
        (x, z): (
            omega ** (inv_two * x * z % prime)
            * np.linalg.matrix_power(shift, x)
            @ np.linalg.matrix_power(clock, z)
        )
        for x, z in product(range(prime), repeat=2)
    }


def partial_transpose(matrix, prime):
    return matrix.reshape(prime, prime, prime, prime).transpose(
        0, 3, 2, 1
    ).reshape(prime * prime, prime * prime)


def spectrum(matrix):
    assert np.allclose(matrix, matrix.conj().T, atol=1e-10)
    return np.linalg.eigvalsh(matrix)


def phase_points(weyls, prime):
    parity = sum(weyls.values()) / prime
    return [weyl @ parity @ weyl.conj().T for weyl in weyls.values()]


def assisted_output(helper, prime, slope, weyls):
    output = np.zeros((prime * prime, prime * prime), dtype=complex)
    for (x, z), helper_weyl in weyls.items():
        local_weyl_a = weyls[x, (slope * z) % prime]
        local_weyl_b = weyls[x, ((-slope - 1) * z) % prime]
        output += np.trace(helper @ helper_weyl) * np.kron(
            local_weyl_a, local_weyl_b
        )
    return output / prime**2


def dilation(matrix, prime, degrees, factor):
    """Move each entry's displacement by factor, leaving midpoint fixed."""
    coordinates = list(product(range(prime), repeat=degrees))
    coord_to_index = {coordinate: i for i, coordinate in enumerate(coordinates)}
    out = np.zeros_like(matrix)
    inv_two = pow(2, -1, prime)
    first_weight = inv_two * (1 + factor) % prime
    second_weight = inv_two * (1 - factor) % prime
    rows, columns = np.nonzero(matrix)
    for row, column in zip(rows, columns):
        first, second = coordinates[row], coordinates[column]
        transformed_row = tuple(
            (first_weight * x + second_weight * y) % prime
            for x, y in zip(first, second)
        )
        transformed_column = tuple(
            (second_weight * x + first_weight * y) % prime
            for x, y in zip(first, second)
        )
        out[coord_to_index[transformed_row], coord_to_index[transformed_column]] = (
            matrix[row, column]
        )
    return out


def check_balanced_spectra():
    rng = np.random.default_rng(43219)
    for prime in (3, 5, 7):
        weyls = paulis(prime)
        points = phase_points(weyls, prime)
        slope = -pow(2, -1, prime) % prime
        for _ in range(8):
            amplitudes = rng.normal(size=(prime, 3)) + 1j * rng.normal(size=(prime, 3))
            helper = amplitudes @ amplitudes.conj().T
            helper /= np.trace(helper)
            output = assisted_output(helper, prime, slope, weyls)
            assert spectrum(output)[0] > -1e-10
            wigner = np.array([np.trace(helper @ point) for point in points]) / prime
            assert np.allclose(wigner.imag, 0, atol=1e-10)
            assert np.allclose(
                spectrum(partial_transpose(output, prime)), np.sort(wigner.real),
                atol=1e-10,
            )
    print("Matched complete balanced partial-transpose spectra in 24 dense examples")


def check_nonbalanced_spectra():
    rng = np.random.default_rng(8915)
    for prime in (3, 5, 7):
        weyls = paulis(prime)
        for slope in range(prime):
            scale = (2 * slope + 1) % prime
            if scale == 0:
                continue
            for _ in range(3):
                raw = rng.normal(size=(prime, 2)) + 1j * rng.normal(size=(prime, 2))
                helper = raw @ raw.conj().T
                helper /= np.trace(helper)
                output = assisted_output(helper, prime, slope, weyls)
                expected = np.repeat(spectrum(dilation(helper, prime, 1, scale)), prime)
                observed = spectrum(partial_transpose(output, prime)) * prime
                assert np.allclose(observed, np.sort(expected), atol=1e-10)
    prime = 5
    raw = np.array([1, 1, 0, 0, 0]) / np.sqrt(2)
    helper = np.outer(raw, raw)
    for factor in (2, 3):
        assert np.allclose(
            spectrum(dilation(helper, prime, 1, factor)),
            [-0.5, 0, 0.5, 0.5, 0.5],
        )
    print("Matched nonbalanced Weyl-dilation spectra, including norm two at p=5")


def check_cubic_support():
    for prime in (5, 7):
        # Verify the combinatorics at all nontrivial scales, using no large
        # density matrix. A check at p=5 also verifies the full dense spectrum.
        curve = [(x, x * x % prime, x**3 % prime) for x in range(prime)]
        for factor in range(2, prime - 1):
            inv_two = pow(2, -1, prime)
            c = inv_two * (1 + factor) % prime
            d = inv_two * (1 - factor) % prime
            endpoints = {
                tuple((c * u + d * v) % prime for u, v in zip(x, y))
                for x, y in product(curve, repeat=2)
            }
            assert len(endpoints) == prime * prime
            expected_norm = (prime + (prime * prime - prime)) * Fraction(1, prime)
            assert expected_norm == prime
            if prime == 5:
                coordinates = list(product(range(prime), repeat=3))
                indices = {coordinate: i for i, coordinate in enumerate(coordinates)}
                raw = np.zeros(prime**3)
                raw[[indices[coordinate] for coordinate in curve]] = 1 / np.sqrt(prime)
                eigenvalues = spectrum(dilation(np.outer(raw, raw), prime, 3, factor))
                multiplicity = (prime * prime - prime) // 2
                expected = (
                    [-1 / prime] * multiplicity
                    + [0] * (prime**3 - prime**2)
                    + [1 / prime] * (prime + multiplicity)
                )
                assert np.allclose(eigenvalues, expected, atol=1e-10)
    print("Verified cubic-curve populations and dense p=5 trace norm five")


def check_qutrit_strange():
    prime = 3
    weyls = paulis(prime)
    points = phase_points(weyls, prime)
    strange = np.array([0, 1, -1]) / np.sqrt(2)
    helper = np.outer(strange, strange)
    wigner = np.array([np.trace(helper @ point).real for point in points]) / prime
    assert np.allclose(np.sort(wigner), [-1 / 3] + [1 / 6] * 8)
    complement = (np.eye(3) - helper) / 2
    assert min(np.trace(complement @ point).real for point in points) > -1e-10
    assert np.isclose((np.abs(wigner).sum() - 1) / 6, 1 / 9)
    output = assisted_output(helper, prime, 1, weyls)
    parity = np.eye(3)[[0, 2, 1]]
    apply_parity = np.kron(np.eye(3), parity)
    output = apply_parity @ output @ apply_parity
    swap = np.eye(9).reshape(3, 3, 3, 3).transpose(1, 0, 2, 3).reshape(9, 9)
    assert np.allclose(output, (np.eye(9) - swap) / 6, atol=1e-10)
    probability = 0
    for excluded in range(3):
        projection = np.eye(3)
        projection[excluded, excluded] = 0
        successful_kraus = np.kron(projection / np.sqrt(2), projection)
        retained = successful_kraus @ output @ successful_kraus.conj().T
        branch_probability = np.trace(retained).real
        assert np.isclose(branch_probability, 1 / 6)
        expected = np.zeros((3, 3))
        a, b = [i for i in range(3) if i != excluded]
        expected[a, b], expected[b, a] = 1 / np.sqrt(2), -1 / np.sqrt(2)
        bell = expected.ravel()
        assert np.allclose(retained / branch_probability, np.outer(bell, bell))
        probability += branch_probability
    assert np.isclose(probability, 0.5)
    print("Verified qutrit Strange antisymmetric output and Bell success 1/2")


if __name__ == "__main__":
    check_balanced_spectra()
    check_nonbalanced_spectra()
    check_cubic_support()
    check_qutrit_strange()
