"""Checks of the simultaneous-readout divisibility criterion."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import numpy as np

from check_hidden_reference import fourier_columns, output_tangent


def two_slds(columns, survival):
    """Construct both output SLDs for a flat Schmidt spectrum."""
    dimension, rank = columns.shape
    weights = np.full(rank, 1 / rank)
    first = output_tangent(columns, weights, survival, 1, 0)[1]
    second = output_tangent(columns, weights, survival, 0, 1)[1]
    return dimension * rank * first, dimension * rank * second


def population_information_after_coherence_pinching(first, second):
    """Optimize the population measurement inside coherence eigenspaces."""
    values, eigenvectors = np.linalg.eigh(second)
    first_rotated = eigenvectors.conj().T @ first @ eigenvectors
    same_eigenspace = np.isclose(values[:, None], values[None, :], atol=1e-12, rtol=0)
    return np.sum(np.abs(first_rotated * same_eigenspace) ** 2) / len(values)


def check_divisor_designs():
    count = 0
    for dimension in range(3, 15):
        for rank in range(2, dimension):
            if dimension % rank == 0:
                block_size = dimension // rank
                columns = np.repeat(np.eye(rank), block_size, axis=0) / np.sqrt(block_size)
                first, second = two_slds(columns, 0.8)
                assert np.linalg.norm(first @ second - second @ first) < 2e-13
                count += 1
            else:
                first, second = two_slds(fourier_columns(dimension, rank), 0.8)
                assert np.linalg.norm(first @ second - second @ first) > 1e-8
                count += 1
    print(f"{count} commuting or noncommuting uniform-diagonal examples checked")


def check_qutrit_pinching():
    columns = fourier_columns(3, 2)
    for survival in np.linspace(0.01, 0.99, 23):
        first, second = two_slds(columns, survival)
        population = population_information_after_coherence_pinching(first, second)
        loss = 6 * survival**2 * (1 - survival) ** 2 / (25 * survival**2 - 18 * survival + 9)
        np.testing.assert_allclose(population, survival**2 - loss, atol=2e-13, rtol=0)
    first, second = two_slds(columns, 0.8)
    np.testing.assert_allclose(np.linalg.norm(first @ second - second @ first), 0.48, atol=1e-14)
    population = population_information_after_coherence_pinching(first, second)
    print(f"Qutrit with rank two and η=.8: optimal population FI at full coherence FI is {population:.12g}")


if __name__ == "__main__":
    check_divisor_designs()
    check_qutrit_pinching()
