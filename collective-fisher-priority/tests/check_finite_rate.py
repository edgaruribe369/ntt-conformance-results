"""Check Casimir sector bounds and sequential Gaussian readouts."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import numpy as np
from numpy.polynomial.hermite import hermgauss

from check_two_copy import copy_sum


def hermitian_basis(dimension):
    for i in range(dimension):
        for j in range(i):
            matrix = np.zeros((dimension, dimension), dtype=complex)
            matrix[i, j] = matrix[j, i] = 1 / np.sqrt(2)
            yield matrix.copy()
            matrix[i, j] *= 1j
            matrix[j, i] *= -1j
            yield matrix
    for i in range(1, dimension):
        diagonal = np.zeros(dimension)
        diagonal[:i] = 1
        diagonal[i] = -i
        yield np.diag(diagonal) / np.sqrt(i * (i + 1))


def square_norm(matrix):
    return np.linalg.norm(matrix, "fro")**2


def commutator(left, right):
    return 1j * (left @ right - right @ left)


def finite_constants(first, second, copies):
    dimension = len(first)
    c = commutator(first, second)
    s_squared = square_norm(c)
    l_a = square_norm(commutator(c, first)) / s_squared
    l_b = square_norm(commutator(c, second)) / s_squared
    moment_bound = 1 + 3 * (copies - 1) / dimension
    gamma = np.sqrt(s_squared) * copies / dimension / np.sqrt(moment_bound)
    lower = (copies * s_squared / dimension
             / (2 * np.sqrt((dimension**2 - 1) * s_squared * moment_bound) + l_a + l_b))
    upper = np.sqrt(copies * s_squared / dimension)
    return gamma, l_a, l_b, lower, upper


def probe_pair(dimension, rng):
    pair = []
    for _ in range(2):
        raw = rng.normal(size=(dimension, dimension)) + 1j * rng.normal(size=(dimension, dimension))
        matrix = raw + raw.conj().T
        matrix -= np.trace(matrix) / dimension * np.eye(dimension)
        pair.append(matrix / np.linalg.norm(matrix, 2))
    return pair


def casimir_examples(rng):
    checked = 0
    for dimension in range(2, 5):
        for copies in range(1, 4):
            operators = [copy_sum(matrix, copies) for matrix in hermitian_basis(dimension)]
            casimir = sum(matrix @ matrix for matrix in operators)
            eigs, vectors = np.linalg.eigh(casimir)
            sectors = np.split(vectors, np.flatnonzero(np.diff(eigs) > 1e-10) + 1, axis=1)
            size = dimension**copies
            for _ in range(5):
                first, second = probe_pair(dimension, rng)
                c = commutator(first, second)
                s_squared = square_norm(c)
                gamma, l_a, l_b, lower, _ = finite_constants(first, second, copies)
                totals = [copy_sum(matrix, copies) for matrix in (first, second, c)]
                losses = np.zeros(2)
                kappa_mean = 0.
                for sector in sectors:
                    rank = sector.shape[1]
                    restricted = [sector.conj().T @ matrix @ sector for matrix in totals]
                    kappa = np.trace(sector.conj().T @ casimir @ sector).real / rank / (dimension**2 - 1)
                    np.testing.assert_allclose(square_norm(restricted[2]) / rank, kappa * s_squared, atol=1e-11)
                    kappa_mean += rank / size * kappa

                    basis_sample = rng.normal(size=(rank, rank)) + 1j * rng.normal(size=(rank, rank))
                    unitary = np.linalg.qr(basis_sample)[0]
                    for index, matrix in enumerate(restricted[:2]):
                        scores = np.diag(unitary.conj().T @ matrix @ unitary).real
                        losses[index] += (square_norm(matrix) - np.sum(scores**2)) / size
                np.testing.assert_allclose(kappa_mean, copies / dimension, atol=1e-11)
                a, b = np.maximum(losses, 0)
                rhs = 2 * np.sqrt((dimension**2 - 1) * a * b) + np.sqrt(l_a * b) + np.sqrt(l_b * a)
                assert rhs + 1e-11 >= gamma and a + b + 1e-11 >= lower
                checked += 1
    return checked


def gaussian_joint_information(first, second, copies, variance):
    """Integrate the two recorded scores in the sequential readout."""
    dimension = len(first)
    values, rotation = np.linalg.eigh(second)
    first = rotation.conj().T @ first @ rotation
    gaps = values[:, None] - values[None, :]
    dephased = np.exp(-gaps**2 / (8 * variance)) * first
    local_readout = np.linalg.eigh(dephased)[1]
    joint_readout = local_readout
    value_sums = values
    for _ in range(1, copies):
        joint_readout = np.kron(joint_readout, local_readout)
        value_sums = (value_sums[:, None] + values[None, :]).ravel()
    a_total = copy_sum(first, copies)
    information = np.zeros(2)
    nodes, weights = hermgauss(56)
    for center in value_sums:
        for node, weight in zip(nodes, weights):
            y = center + np.sqrt(2 * variance) * node
            exponents = -(y - value_sums)**2 / (4 * variance)
            instrument = np.exp(exponents - max(exponents))
            vectors = instrument[:, None] * joint_readout
            norms = np.sum(np.abs(vectors)**2, axis=0)
            conditional = norms / np.sum(norms)
            observed_a = np.sum(vectors.conj() * (a_total @ vectors), axis=0).real
            observed_b = np.sum(np.abs(vectors)**2 * value_sums[:, None], axis=0)
            scores = np.zeros((2, len(norms)))
            np.divide([observed_a, observed_b], norms, out=scores, where=norms > 0)
            information += weight * ((scores**2 @ conditional) / (len(value_sums) * np.sqrt(np.pi)))
    return information, copies * square_norm(dephased) / dimension


def gaussian_examples(rng):
    checked = 0
    for dimension in (2, 3):
        for copies in (1, 2, 3):
            for _ in range(3):
                first, second = probe_pair(dimension, rng)
                gamma, l_a, l_b, lower, upper = finite_constants(first, second, copies)
                variance = upper / 2
                limits = copies * np.array([square_norm(first), square_norm(second)]) / dimension
                values, local = gaussian_joint_information(first, second, copies, variance)
                a, b = np.maximum(limits - values, 0)
                tolerance = 3e-5
                assert values[0] + tolerance >= local
                assert b <= variance + tolerance
                assert a + b <= upper + tolerance
                assert a + b + tolerance >= lower
                assert (2 * np.sqrt((dimension**2 - 1) * a * b) + np.sqrt(l_a * b)
                        + np.sqrt(l_b * a) + tolerance >= gamma)
                checked += 1
    return checked


def main():
    rng = np.random.default_rng(90371)
    print(f"{casimir_examples(rng)} matrix Casimir and sector measurement tests passed")
    print(f"{gaussian_examples(rng)} sequential Gaussian readouts passed quadrature and loss bounds")


if __name__ == "__main__":
    main()
