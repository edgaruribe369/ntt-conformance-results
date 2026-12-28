"""Check exact two-copy Fisher values using explicit spin-one POVMs."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import numpy as np


PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
TRIPLET_AXES = np.array([[-1, 1j, 0], [0, 0, 1], [0, 0, 1], [1, 1j, 0]]) / np.sqrt(2)
SINGLET = np.array([0, 1, -1, 0]) / np.sqrt(2)


def copy_sum(operator, copies):
    dimension = len(operator)
    operators = []
    for index in range(copies):
        operators.append(
            np.kron(np.kron(np.eye(dimension**index), operator), np.eye(dimension**(copies-index-1)))
        )
    return sum(operators)


def spin_one_measurement(first, second, weights):
    """Construct the physical two-qubit POVM for a weighted pair of SLDs."""
    metric = weights[0] * np.outer(first, first) + weights[1] * np.outer(second, second)
    values, axes = np.linalg.eigh(metric)
    high, low = values[-1], max(values[-2], 0)
    t = min(2/3, np.sqrt(high) / (np.sqrt(high) + np.sqrt(low)))
    primary = axes[:, -1]
    secondary = axes[:, -2]
    orientation = np.column_stack((primary, secondary, np.cross(primary, secondary)))
    x, y, z = (TRIPLET_AXES @ orientation).T
    effects = [np.outer(SINGLET, SINGLET.conj())]
    for mass, axis in ((t, y), (1-t, x)):
        p = 1 / (3 * mass)
        for phase in (1j, -1j):
            state = np.sqrt(p) * axis + phase * np.sqrt(max(1-p, 0)) * z
            effects.append((3 * mass / 2) * np.outer(state, state.conj()))
    np.testing.assert_allclose(sum(effects), np.eye(4), atol=6e-15)
    return effects, high, low


def scalar_fisher(effects, operators):
    dimension = len(operators[0])
    values = np.array([np.trace(effect).real for effect in effects])
    scores = np.array([[np.trace(effect @ operator).real for effect in effects] for operator in operators])
    return np.sum(scores**2 / (dimension * values), axis=1)


def exact_gain(high, low):
    if high >= 4 * low:
        return 0
    return 8 * (high + low - np.sqrt(high * low)) / 3 - 2 * high


def evaluate_pair(first, second, weights):
    effects, high, low = spin_one_measurement(first, second, weights)
    first_operator = np.einsum("i,ijk->jk", first, PAULI)
    second_operator = np.einsum("i,ijk->jk", second, PAULI)
    values = scalar_fisher(effects, [copy_sum(first_operator, 2), copy_sum(second_operator, 2)])
    gain = exact_gain(high, low)
    np.testing.assert_allclose(np.dot(weights, values), 2 * high + gain, rtol=4e-14, atol=4e-14)
    return gain


def full_second_endpoint(population, coherence, copies):
    total_a = copy_sum(population, copies)
    total_z = copy_sum(coherence, copies)
    values, vectors = np.linalg.eigh(total_z)
    breaks = np.flatnonzero(np.diff(values) > 1e-9) + 1
    retained = 0
    for block in np.split(vectors, breaks, axis=1):
        compressed = block.conj().T @ total_a @ block
        retained += np.linalg.norm(compressed, "fro")**2
    return retained / len(total_a)


def random_pauli_cases(rng):
    improved = 0
    for _ in range(360):
        first, second = rng.normal(size=(2, 3))
        weights = np.exp(rng.normal(size=2))
        improved += evaluate_pair(first, second, weights) > 1e-10
    print(f"360 two-copy spin-one POVMs matched the exact support; {improved} strictly beat product readouts")


def endpoint_cases(rng):
    checked = 0
    for dimension in range(2, 5):
        for _ in range(20):
            raw = rng.normal(size=(dimension, dimension)) + 1j * rng.normal(size=(dimension, dimension))
            population = raw + raw.conj().T
            population -= np.trace(population) / dimension * np.eye(dimension)
            # Integers create accidental equal total coherence eigenvalues.
            coherence = np.diag(rng.integers(-2, 3, size=dimension).astype(float))
            coherence -= np.trace(coherence) / dimension * np.eye(dimension)
            expected = full_second_endpoint(population, coherence, 1)
            for copies in (2, 3):
                actual = full_second_endpoint(population, coherence, copies)
                np.testing.assert_allclose(actual / copies, expected, atol=3e-13)
                checked += 1
    print(f"{checked} collective endpoints with degenerate sums preserved the single-copy rate")


def dense_slds(frame, survival):
    """Build derivatives from an explicit probe and independent memory noise."""
    dimension, rank = frame.shape
    size = dimension * rank
    psi = frame.reshape(-1) / np.sqrt(rank)
    rho = np.outer(psi, psi.conj())
    blocks = rho.reshape(dimension, rank, dimension, rank)
    diagonal = np.einsum("ij,ikjl->ikjl", np.eye(dimension), blocks).reshape(size, size)
    center = np.eye(size) / size
    results = []
    for derivative in (diagonal - center, rho - diagonal):
        reshaped = derivative.reshape(dimension, rank, dimension, rank)
        reduced = np.trace(reshaped, axis1=1, axis2=3)
        tangent = survival * derivative + (1 - survival) * np.kron(reduced, np.eye(rank) / rank)
        results.append(size * tangent)
    return results


def qubit_planes(frame):
    dimension, rank = frame.shape
    projection = frame @ frame.conj().T
    compression = dimension / rank * np.abs(projection)**2
    values, vectors = np.linalg.eigh(compression)
    right = np.kron(projection, np.eye(rank))
    left_basis = np.einsum("ij,ik->ikj", np.eye(dimension), frame).reshape(dimension * rank, dimension)
    left_basis *= np.sqrt(dimension / rank)
    result = []
    for t, x in zip(values, vectors.T):
        if 1e-10 < t < 1 - 1e-10:
            first = left_basis @ x
            next_vector = (right @ first - t * first) / np.sqrt(t * (1-t))
            result.append(np.column_stack((first, next_vector)))
    return result


def physical_example(frame, survival, angle_eigenvalue, plane_count):
    dimension, rank = frame.shape
    alpha = survival * rank
    beta = (1 - survival) * dimension / rank
    t = angle_eigenvalue
    first = np.array([0, 0, alpha / 2])
    second = np.array([beta * np.sqrt(t * (1 - t)), 0, (beta * (2*t-1) - alpha) / 2])
    weight = np.dot(first, first) / np.dot(second, second)
    effects, high, low = spin_one_measurement(first, second, (1, weight))
    operators = dense_slds(frame, survival)
    planes = qubit_planes(frame)
    assert len(planes) == plane_count
    singles = [[plane.conj().T @ op @ plane for op in operators] for plane in planes]
    for plane, pair in zip(planes, singles):
        for operator, compressed in zip(operators, pair):
            np.testing.assert_allclose(operator @ plane, plane @ compressed, atol=2e-12)
    pair_gain = 0
    for first_block in singles:
        for second_block in singles:
            summed = [np.kron(left, np.eye(2)) + np.kron(np.eye(2), right)
                      for left, right in zip(first_block, second_block)]
            expected_offsets = [np.trace(op).real / 4 for op in summed]
            fi = scalar_fisher(effects, summed)
            reduced = fi - np.array(expected_offsets)**2
            pair_gain += np.dot((1, weight), reduced) - 2 * high
    block_gain = 4 * pair_gain / (dimension * rank)**2
    probability = 2 * plane_count / (dimension * rank)
    np.testing.assert_allclose(block_gain, probability**2 * exact_gain(high, low), atol=5e-13)
    assert block_gain > 0
    print(f"d={dimension}, r={rank}, eta={survival:g}: balanced v={weight:.9f}, two-copy gain={block_gain:.10g}")


def main():
    rng = np.random.default_rng(30210)
    random_pauli_cases(rng)
    endpoint_cases(rng)
    simplex = np.exp(2j * np.pi * np.outer(np.arange(3), np.arange(2)) / 3) / np.sqrt(3)
    physical_example(simplex, .2, .5, 2)
    bloch_vectors = np.vstack((np.eye(3), -np.eye(3)))
    bloch_vectors = np.tile(bloch_vectors, (4, 1))
    projectors = (np.eye(2) + np.einsum("ij,jkl->ikl", bloch_vectors, PAULI)) / 2
    octahedra = np.linalg.eigh(projectors)[1][:, :, -1] / np.sqrt(12)
    physical_example(octahedra, .6, 1/3, 3)


if __name__ == "__main__":
    main()
