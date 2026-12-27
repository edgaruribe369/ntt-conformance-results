"""Check the signed-center reference curve using direct output diagonalization."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import numpy as np


def output_terms(columns):
    """Build identity, coherence, and diagonal pieces from a Schmidt isometry."""
    d, rank = columns.shape
    state = columns.reshape(-1) / np.sqrt(rank)
    phase_block = np.outer(state, state.conj())
    diagonal = np.zeros((d * rank, d * rank), dtype=complex)
    for index in range(d):
        block = slice(index * rank, (index + 1) * rank)
        diagonal[block, block] = np.outer(columns[index], columns[index].conj()) / rank
    return np.eye(d * rank) / rank, phase_block, diagonal


def output_and_tangent(columns, population):
    d = columns.shape[0]
    identity, phase, diagonal = output_terms(columns)
    output = (
        (1 - population) * identity
        + (d * (1 - population) - 1) * phase
        + d * (2 * population - 1) * diagonal
    ) / (d - 1)
    tangent = (-identity - d * phase + 2 * d * diagonal) / (d - 1)
    return output, tangent


def metrics(output, tangent):
    eigenvalues, eigenvectors = np.linalg.eigh(output)
    weights = np.abs(eigenvectors.conj().T @ tangent @ eigenvectors) ** 2
    left = eigenvalues[:, None]
    right = eigenvalues[None, :]
    difference = left - right
    midpoint = 2 / (left + right)
    log_difference = np.log(left) - np.log(right)
    bkm = np.divide(log_difference, difference, out=midpoint.copy(),
                    where=np.abs(difference) > 1e-12)
    rld = (1 / left + 1 / right) / 2
    return np.array([np.sum(weights * term) for term in (midpoint, bkm, rld)])


def relative_entropy(state, comparator):
    values, _ = np.linalg.eigh(state)
    other, vectors = np.linalg.eigh(comparator)
    diagonal = np.real(np.diag(vectors.conj().T @ state @ vectors))
    return np.dot(values, np.log(values)) - np.dot(diagonal, np.log(other))


def main():
    rng = np.random.default_rng(592602)
    comparisons = 0
    largest = 0.0
    finite = 0
    for d in range(3, 11):
        P_center = d / (d + 1)
        for rank in range(2, d + 1):
            Fourier = np.exp(2j * np.pi * np.outer(np.arange(d), np.arange(rank)) / d)
            Fourier /= np.sqrt(d)
            expected = d * (2 - 1 / rank) / (d - 1 + 1 / rank)
            state, tangent = output_and_tangent(Fourier, P_center)
            assert np.max(np.abs(metrics(state, tangent * np.sqrt(d) / (d + 1))
                                 - expected)) < 1e-12
            a, b = 1 - 0.99 / d, 1 - 0.25 / d
            Ra, _ = output_and_tangent(Fourier, a)
            Rb, _ = output_and_tangent(Fourier, b)
            finite_target = relative_entropy(Ra, Rb)
            for _ in range(18):
                entries = rng.normal(size=(d, rank)) + 1j * rng.normal(size=(d, rank))
                columns, _ = np.linalg.qr(entries)
                state, tangent = output_and_tangent(columns, P_center)
                actual = metrics(state, tangent * np.sqrt(d) / (d + 1))
                largest = max(largest, float(np.max(actual - expected)))
                assert np.max(actual) <= expected + 1e-11
                comparisons += 1
                Ra, _ = output_and_tangent(columns, a)
                Rb, _ = output_and_tangent(columns, b)
                assert relative_entropy(Ra, Rb) <= finite_target + 1e-12
                finite += 1
    print(f"{comparisons} random Schmidt subspaces passed SLD/BKM/RLD comparisons; "
          f"largest excess {largest:.2g}")
    print(f"{finite} independent finite relative-entropy comparisons passed")


if __name__ == "__main__":
    main()
