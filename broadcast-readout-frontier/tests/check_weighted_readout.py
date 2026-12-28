"""Validate weighted Fisher information from explicit output derivatives."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import numpy as np


def fourier_frame(dimension, modes):
    positions = np.arange(dimension)
    phase = 2j * np.pi * np.outer(positions, modes) / dimension
    return np.exp(phase) / np.sqrt(dimension)


def output_slds(frame, survival):
    """Differentiate on the system and apply the reference channel directly."""
    dimension, rank = frame.shape
    probe = frame.reshape(-1) / np.sqrt(rank)
    state = np.outer(probe, probe.conj())
    blocks = state.reshape(dimension, rank, dimension, rank)
    diagonal = np.zeros_like(blocks)
    for index in range(dimension):
        diagonal[index, :, index, :] = blocks[index, :, index, :]
    centered = np.eye(dimension * rank).reshape(blocks.shape) / (dimension * rank)
    results = []
    for tangent in [diagonal - centered, blocks - diagonal]:
        system_marginal = np.trace(tangent, axis1=1, axis2=3)
        replacement = np.kron(system_marginal, np.eye(rank) / rank)
        tangent = survival * tangent.reshape(state.shape) + (1 - survival) * replacement
        results.append(dimension * rank * tangent)
    return results


def eigenblocks(values, eigenvectors, tolerance=5e-11):
    splits = np.flatnonzero(np.diff(values) > tolerance) + 1
    return np.split(eigenvectors, splits, axis=1)


def full_coherence_readout(population, coherence):
    """Refine coherence SLD eigenspaces by the compressed population SLD."""
    columns = []
    for block in eigenblocks(*np.linalg.eigh(coherence)):
        compressed = block.conj().T @ population @ block
        columns.append(block @ np.linalg.eigh(compressed)[1])
    return np.concatenate(columns, axis=1)


def principal_blocks(frame):
    """Construct two-dimensional blocks from the frame projection."""
    dimension, rank = frame.shape
    projection = frame @ frame.conj().T
    compressed = dimension / rank * abs(projection)**2
    spectrum, vectors = np.linalg.eigh(compressed)
    s = np.kron(projection, np.eye(rank))
    q_basis = np.zeros((dimension * rank, dimension), dtype=complex)
    for index in range(dimension):
        q_basis[index*rank:(index+1)*rank, index] = frame[index] / np.sqrt(rank / dimension)
    pairs = []
    for mu, vector in zip(spectrum, vectors.T):
        if 2e-10 < mu < 1 - 2e-10:
            first = q_basis @ vector
            second = (s @ first - mu * first) / np.sqrt(mu * (1 - mu))
            pairs.append(np.column_stack([first, second]))
    if not pairs:
        return spectrum, pairs, np.eye(dimension * rank)
    columns = np.concatenate(pairs, axis=1)
    np.testing.assert_allclose(columns.conj().T @ columns, np.eye(columns.shape[1]), atol=2e-11)
    basis = np.linalg.qr(columns, mode="complete")[0]
    return spectrum, pairs, basis[:, columns.shape[1]:]


def weighted_readout(population, coherence, pairs, rest, weights):
    """Optimize a projective readout from the actual SLDs in every block."""
    alpha, beta = weights
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    columns = []
    for pair in pairs:
        u, v = [0.5 * np.einsum("kij,ji->k", pauli, pair.conj().T @ sld @ pair).real
                for sld in (population, coherence)]
        objective = alpha * np.outer(u, u) + beta * np.outer(v, v)
        axis = np.linalg.eigh(objective)[1][:, -1]
        observable = np.einsum("k,kij->ij", axis, pauli)
        columns.append(pair @ np.linalg.eigh(observable)[1])
    if rest.shape[1] > 0:
        residual_pop = rest.conj().T @ population @ rest
        for eigenspace in eigenblocks(*np.linalg.eigh(residual_pop)):
            block = rest @ eigenspace
            compressed = block.conj().T @ coherence @ block
            columns.append(block @ np.linalg.eigh(compressed)[1])
    return np.concatenate(columns, axis=1)


def classical_fisher(readout, population, coherence):
    size = len(population)
    np.testing.assert_allclose(readout.conj().T @ readout, np.eye(size), atol=2e-11)
    scores = [np.diagonal(readout.conj().T @ sld @ readout).real
              for sld in [population, coherence]]
    return np.mean(np.array(scores)**2, axis=1)


def predictable_loss(dimension, rank, survival, compressed_spectrum, weights):
    alpha, beta = weights
    a = survival * rank
    t = dimension * (1 - survival) / rank
    mu = compressed_spectrum[(compressed_spectrum > 2e-10) & (compressed_spectrum < 1 - 2e-10)]
    gap_sq = (a - t)**2 + 4 * a * t * (1 - mu)
    trace = (alpha * a**2 + beta * gap_sq) / 4
    determinant = alpha * beta * a**2 * t**2 * mu * (1 - mu) / 4
    discriminant = np.maximum(0, trace**2 - 4 * determinant)
    largest = (trace + np.sqrt(discriminant)) / 2
    smallest = np.divide(determinant, largest, out=np.zeros_like(largest), where=largest > 0)
    return 2 * np.sum(smallest) / (dimension * rank)


def endpoint_loss(dimension, rank, survival, compressed_spectrum):
    a = survival * rank
    t = dimension * (1 - survival) / rank
    mu = compressed_spectrum[(compressed_spectrum > 2e-10) & (compressed_spectrum < 1 - 2e-10)]
    gap_sq = (a - t)**2 + 4 * a * t * (1 - mu)
    if a == 0 or t == 0:
        return 0
    return 2 * a**2 * t**2 * np.sum(mu * (1 - mu) / gap_sq) / (dimension * rank)


def check(frame, survival, weights):
    dimension, rank = frame.shape
    population, coherence = output_slds(frame, survival)
    spectrum, pairs, rest = principal_blocks(frame)
    pop_qfi = survival**2 * (rank - 1)
    coh_qfi = (dimension - 1) * survival**2 * rank + (1 - survival**2) * (dimension / rank - 1)
    endpoint = full_coherence_readout(population, coherence)
    endpoint_fisher = classical_fisher(endpoint, population, coherence)
    loss = endpoint_loss(dimension, rank, survival, spectrum)
    np.testing.assert_allclose(endpoint_fisher, [pop_qfi - loss, coh_qfi], atol=1e-11)
    for direction in weights:
        optimum = np.dot(direction, [pop_qfi, coh_qfi])
        optimum -= predictable_loss(dimension, rank, survival, spectrum, direction)
        readout = weighted_readout(population, coherence, pairs, rest, direction)
        measured = np.dot(direction, classical_fisher(readout, population, coherence))
        np.testing.assert_allclose(measured, optimum, atol=2e-11)
    return endpoint_fisher[0], endpoint_fisher[1], loss, len(weights)


def main():
    rng = np.random.default_rng(20327)
    weight_grid = [(1, 0), (0, 1), (.5, .5), (.23, .77), (.96, .04), (.02, .98)]
    checks = 0
    weighted_checks = 0
    print("Simplex readout examples at reference survival 0.8")
    print("d   r   population_FI   coherence_FI   population_loss")
    for dimension in range(3, 13):
        rank = dimension - 1
        simplex = fourier_frame(dimension, np.arange(rank))
        c = (dimension - 2) / (dimension - 1)
        expected = np.array([c] * rank + [1.0])
        np.testing.assert_allclose(principal_blocks(simplex)[0], expected, atol=2e-13)
        results = check(simplex, .8, weight_grid)
        print(dimension, rank, *(f"{value:.10f}" for value in results[:3]))
        for survival in np.linspace(0.005, 0.995, 21):
            phases = np.exp(2j * np.pi * rng.random(dimension))
            frame = simplex * phases[:, None]
            weighted_checks += check(frame, float(survival), weight_grid)[3]
            checks += 1
    for dimension in range(3, 13):
        for rank in range(1, dimension + 1):
            resonance = dimension / (dimension + rank**2)
            for survival in (0.01, resonance, 0.7, 0.99):
                modes = rng.choice(dimension, rank, replace=False)
                frame = fourier_frame(dimension, modes)
                weighted_checks += check(frame, survival, weight_grid)[3]
                checks += 1
            if dimension % rank == 0:
                block_frame = np.repeat(np.eye(rank), dimension // rank, axis=0)
                block_frame = block_frame / np.sqrt(dimension // rank)
                for survival in (0, .2, .8, 1):
                    weighted_checks += check(block_frame, survival, weight_grid)[3]
                    checks += 1
    print(f"{checks} explicit endpoint and {weighted_checks} weighted readout checks passed")


if __name__ == "__main__":
    main()
