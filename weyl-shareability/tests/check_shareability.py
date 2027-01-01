#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check pure receiver shareability by two independent finite computations."""

from itertools import product

import numpy as np

TOL = 2e-9


def unit(vector):
    return np.asarray(vector, dtype=complex) / np.linalg.norm(vector)


def field_points(prime, sites):
    return np.array(tuple(product(range(prime), repeat=sites)), dtype=int)


def support_intersection(vector, matrix, prime):
    """Find a common AB and AE support vector in a conserved-sum sector."""
    points = field_points(prime, len(matrix))
    index = {tuple(row): number for number, row in enumerate(points)}
    dimension = len(points)
    for shift in points:
        constraints = np.zeros((dimension**2, 2 * dimension), dtype=complex)
        for r, t in product(range(dimension), repeat=2):
            left = (points[t] + matrix @ points[r] - shift) % prime
            right = (points[r] + matrix @ points[t] - shift) % prime
            constraints[dimension * t + r, r] = vector[index[tuple(left)]]
            constraints[dimension * t + r, dimension + t] = -vector[index[tuple(right)]]
        if np.linalg.svd(constraints, compute_uv=False)[-1] < TOL:
            return True
    return False


def characteristics(vector, prime, sites):
    points = field_points(prime, sites)
    labels = field_points(prime, 2 * sites)
    index = {tuple(row): number for number, row in enumerate(points)}
    phases = np.exp(2j * np.pi * np.arange(prime) / prime)
    half = pow(2, -1, prime)
    result = []
    for label in labels:
        x, z = label[:sites], label[sites:]
        shifted = [index[tuple(row)] for row in (points + x) % prime]
        result.append(np.vdot(vector[shifted], phases[((points + half * x) @ z) % prime] * vector))
    return labels, np.asarray(result)


def criterion(vector, matrix, prime):
    """Test the characteristic magnitude, alternating form and phase character."""
    sites = len(matrix)
    labels, chi = characteristics(vector, prime, sites)
    index = {tuple(row): number for number, row in enumerate(labels)}
    mapped = np.column_stack((labels[:, :sites] @ matrix.T, labels[:, sites:] @ matrix)) % prime
    transformed = chi[[index[tuple(row)] for row in mapped]]
    if not np.allclose(abs(chi), abs(transformed), atol=TOL):
        return False
    active = np.abs(chi) > TOL
    active_labels = labels[active]
    linear = np.eye(sites, dtype=int) - matrix @ matrix
    x, z = active_labels[:, :sites], active_labels[:, sites:]
    form = z @ linear @ x.T - x @ linear.T @ z.T
    if np.any(form % prime):
        return False
    roots = np.exp(2j * np.pi * np.arange(prime) / prime)
    ratio = chi[active] / transformed[active]
    return bool(np.any(np.all(abs(roots[(labels @ active_labels.T) % prime] - ratio) < TOL, axis=1)))


def pure_receiver(vector, slope, prime):
    pure = np.zeros((prime,) * 3, dtype=complex)
    for j, r in product(range(prime), repeat=2):
        pure[(j + (1 - slope) * r) % prime, (j - slope * r) % prime, r] = (
            vector[j] / np.sqrt(prime)
        )
    return pure


def entanglement_negativity(state, prime):
    transposed = state.reshape((prime,) * 4).transpose(0, 3, 2, 1)
    return -np.minimum(np.linalg.eigvalsh(transposed.reshape(prime**2, prime**2)), 0).sum()


def entropy(matrix):
    spectrum = np.linalg.eigvalsh(matrix)
    spectrum = spectrum[spectrum > TOL]
    return -np.sum(spectrum * np.log2(spectrum))


def check_criterion():
    rng = np.random.default_rng(4919)
    tested = 0
    for prime in (3, 5):
        points = np.arange(prime)
        root = np.exp(2j * np.pi / prime)
        parity = unit(rng.normal(size=prime) + 1j * rng.normal(size=prime))
        parity = unit(parity + parity[-points % prime])
        basis = np.eye(prime)
        candidates = [
            basis[0],
            unit(root ** (points**2 % prime)),
            unit(rng.normal(size=prime) + 1j * rng.normal(size=prime)),
            np.roll(parity, 1) * root**points,
            unit(basis[1] + basis[-1]),
            unit(basis[1] - basis[-1]),
        ]
        for slope in range(2, prime):
            matrix = np.array([[slope]])
            for vector in candidates:
                assert support_intersection(vector, matrix, prime) == criterion(vector, matrix, prime)
                tested += 1
    prime = 3
    points = field_points(prime, 2)
    root = np.exp(2j * np.pi / prime)
    phased = unit(root ** (points[:, 0] * points[:, 1]))
    diagonal = unit((points[:, 0] == points[:, 1]).astype(float))
    generic = unit(rng.normal(size=9) + 1j * rng.normal(size=9))
    for matrix in (np.eye(2, dtype=int) * 2, np.array([[2, 1], [0, 2]])):
        for vector in (phased, diagonal, generic, np.eye(9)[0]):
            assert support_intersection(vector, matrix, prime) == criterion(vector, matrix, prime)
            tested += 1
    print(f"Weyl criterion agrees with finite support-intersection test on {tested} seeds")


def check_operational_example():
    p = 5
    seed = unit(np.eye(p)[1] + np.eye(p)[-1])
    psi = pure_receiver(seed, -1, p)
    np.testing.assert_allclose(psi, psi.transpose(0, 2, 1), atol=TOL)
    assert support_intersection(seed, np.array([[-1]]), p)
    assert not support_intersection(seed, np.array([[2]]), p)
    rho = psi.reshape(p**2, p) @ psi.reshape(p**2, p).conj().T
    np.testing.assert_allclose(entanglement_negativity(rho, p), 0.5, atol=TOL)
    receiver_povm = [np.diag(((np.arange(p) == (t+1) % p) |
                             (np.arange(p) == (t-1) % p)) / 2) for t in range(p)]
    np.testing.assert_allclose(sum(receiver_povm), np.eye(p), atol=TOL)
    for effect in receiver_povm:
        kraus = np.kron(np.eye(p), np.sqrt(effect))
        conditional = kraus @ rho @ kraus
        probability = np.trace(conditional).real
        np.testing.assert_allclose(probability, 1 / p, atol=TOL)
        conditional /= probability
        alice = np.trace(conditional.reshape((p,) * 4), axis1=1, axis2=3)
        np.testing.assert_allclose(entropy(alice) - entropy(conditional), 0.5, atol=TOL)
    print("Verified the five-level direction gap: Bob extension and reverse coherent information 1/2")

    p = 3
    strange = unit([0, 1, -1])
    psi = pure_receiver(strange, -1, p)
    np.testing.assert_allclose(psi, -psi.transpose(0, 2, 1), atol=TOL)
    alice_extension = psi[:, :, -np.arange(p) % p]
    np.testing.assert_allclose(alice_extension, -alice_extension.transpose(2, 1, 0), atol=TOL)
    rho = psi.reshape(p**2, p) @ psi.reshape(p**2, p).conj().T
    np.testing.assert_allclose(entanglement_negativity(rho, p), 1 / 3, atol=TOL)
    print("Verified both qutrit extensions for the balanced Strange seed")


if __name__ == "__main__":
    check_criterion()
    check_operational_example()
