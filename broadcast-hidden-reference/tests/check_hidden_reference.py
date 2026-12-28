"""Independent checks for channel metrology with a depolarized reference."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import numpy as np


def fourier_columns(dimension, rank):
    rows = np.arange(dimension)[:, None]
    columns = np.arange(rank)[None, :]
    return np.exp(2j * np.pi * rows * columns / dimension) / np.sqrt(dimension)


def random_columns(rng, dimension, rank):
    matrix = rng.normal(size=(dimension, rank)) + 1j * rng.normal(size=(dimension, rank))
    return np.linalg.qr(matrix, mode="reduced")[0]


def output_tangent(columns, weights, survival, population, coherence):
    """Construct the center output and tangent on system and reference."""
    dimension, rank = columns.shape
    amplitudes = columns * np.sqrt(weights)
    probe = amplitudes.reshape(-1)
    projector = np.outer(probe, probe.conj())
    dephased = projector * np.kron(np.eye(dimension), np.ones((rank, rank)))
    marginal = amplitudes @ amplitudes.conj().T
    marginal_diagonal = np.diag(np.diag(marginal))
    reference = np.diag(weights)

    live = (
        population * (dephased - np.kron(np.eye(dimension) / dimension, reference))
        + coherence * (projector - dephased)
    )
    lost = (
        population * (marginal_diagonal - np.eye(dimension) / dimension)
        + coherence * (marginal - marginal_diagonal)
    )
    output = survival * live + (1 - survival) * np.kron(lost, np.eye(rank) / rank)
    center_eigenvalues = np.tile((survival * weights + (1 - survival) / rank) / dimension, dimension)
    return center_eigenvalues, output


def metric_values(center, tangent):
    """Compute the SLD and BKM metrics from their spectral kernels."""
    left = center[:, None]
    right = center[None, :]
    difference = left - right
    log_kernel = np.broadcast_to(1 / left, difference.shape).copy()
    np.divide(
        np.log(left) - np.log(right),
        difference,
        out=log_kernel,
        where=difference != 0,
    )
    entry_weights = np.abs(tangent) ** 2
    return (
        np.sum(entry_weights * 2 / (left + right)),
        np.sum(entry_weights * log_kernel),
    )


def candidate_bound(dimension, rank, survival, population, coherence):
    """Value from product and flat Schmidt endpoint probes."""
    a, z = population**2, coherence**2
    p = survival**2
    lost_flat = dimension / rank - 1
    if a >= z:
        product = (dimension - 1) * a
        flat = a * (p * (dimension - 1) + (1 - p) * lost_flat)
        flat += z * p * dimension * (rank - 1)
    else:
        product = (dimension - 1) * z
        flat = a * p * (rank - 1)
        flat += z * (p * rank * (dimension - 1) + (1 - p) * lost_flat)
    return product, flat


def check_random_probes():
    rng = np.random.default_rng(1191125)
    count = 0
    maximum_excess = 0.0
    for dimension in range(2, 9):
        for rank in range(1, dimension + 1):
            for survival in (0.01, 0.15, 0.4, np.sqrt(1 / (rank + 1)), 0.7, 0.95, 0.995):
                for trial in range(12):
                    population, coherence = rng.uniform(-1, 1, size=2)
                    weights = rng.dirichlet(np.full(rank, (0.1, 0.5, 2)[trial % 3]))
                    columns = random_columns(rng, dimension, rank)
                    values = metric_values(*output_tangent(
                        columns, weights, survival, population, coherence
                    ))
                    upper = max(candidate_bound(dimension, rank, survival, population, coherence))
                    maximum_excess = max(maximum_excess, max(values) - upper)
                    assert max(values) <= upper + 2e-12, (dimension, rank, survival, values, upper)
                    assert values[0] <= values[1] + 2e-12

                    if trial < 2:
                        optimal_columns = (
                            np.eye(dimension)[:, :rank] if abs(population) >= abs(coherence)
                            else fourier_columns(dimension, rank)
                        )
                        flat = np.full(rank, 1 / rank)
                        pure = np.eye(rank)[0]
                        for spectrum, expected in zip(
                            (pure, flat),
                            candidate_bound(dimension, rank, survival, population, coherence),
                        ):
                            measured = metric_values(*output_tangent(
                                optimal_columns, spectrum, survival, population, coherence
                            ))
                            np.testing.assert_allclose(measured, expected, atol=2e-12, rtol=0)
                    count += 1
    print(f"{count} random complex probes satisfy both endpoint bounds; max excess {maximum_excess:.3g}")


def check_fourier_is_not_always_optimal_at_fixed_spectrum():
    """Construct an orthonormal pair that improves on Fourier at fixed weights."""
    dimension, rank = 3, 2
    weights = np.array([0.8, 0.2])
    survival = 0.5
    lost = (1 - survival) / rank
    q = survival * weights + lost
    mix = (survival * np.eye(rank) + lost) * weights
    gram = mix.T @ np.diag(1 / q) @ mix
    gram[0, 1] += survival**2 * np.prod(weights) * np.log(q[0] / q[1]) / (q[0] - q[1])
    gram[1, 0] = gram[0, 1]

    eigvals, eigvecs = np.linalg.eigh(gram)
    assert eigvals[0] < 0
    intensities = np.full((dimension, rank), 1 / dimension)
    intensities[0] += 0.15 * eigvecs[:, 0]
    intensities[1] -= 0.15 * eigvecs[:, 0]
    lengths = np.sqrt(intensities[:, 0] * intensities[:, 1])
    phase = np.arccos((lengths[2] ** 2 - lengths[0] ** 2 - lengths[1] ** 2) / (2 * lengths[0] * lengths[1]))
    third_phase = np.angle(-(lengths[0] + lengths[1] * np.exp(1j * phase)))
    tilted = np.sqrt(intensities).astype(complex)
    tilted[:, 1] *= np.exp(1j * np.array([0, phase, third_phase]))
    np.testing.assert_allclose(tilted.conj().T @ tilted, np.eye(rank), atol=5e-15)
    regular = fourier_columns(dimension, rank)
    base = metric_values(*output_tangent(regular, weights, survival, 0, 1))
    altered = metric_values(*output_tangent(tilted, weights, survival, 0, 1))
    assert altered[1] > base[1] > 0
    assert altered[0] < base[0]
    assert altered[1] < max(candidate_bound(dimension, rank, survival, 0, 1))
    print(f"At fixed unequal weights the nonuniform subspace improves BKM by {altered[1] - base[1]:.9g}")


def classical_entropy(p, q):
    return np.sum(p * np.log(p / q))


def check_finite_turn():
    """Compare exact finite relative entropy at the quadratic tie."""
    dimension, rank = 3, 2
    survival = np.sqrt(3 / 7)
    columns = fourier_columns(dimension, rank)
    weights = np.full(rank, 1 / rank)
    center, tangent = output_tangent(columns, weights, survival, 0, 1)
    flat_direction = np.linalg.eigvalsh(tangent)
    product_direction = np.array([2 / 3, -1 / 3, -1 / 3])
    product_center = np.full(dimension, 1 / dimension)
    flat_cubic = (dimension * rank) ** 2 * np.sum(flat_direction**3)
    product_cubic = dimension**2 * np.sum(product_direction**3)

    np.testing.assert_allclose(metric_values(center, tangent), [2, 2], atol=1e-14)
    np.testing.assert_allclose(
        flat_cubic - product_cubic,
        -9 / 14 + 27 * np.sqrt(21) / 98,
        atol=1e-14,
    )
    for deviation in (-0.004, -0.002, 0.002, 0.004):
        flat = center + deviation * flat_direction
        product = product_center + deviation * product_direction
        orientations = (
            classical_entropy(flat, center) - classical_entropy(product, product_center),
            classical_entropy(center, flat) - classical_entropy(product_center, product),
        )
        assert all(value * deviation < 0 for value in orientations)
    print(f"Finite qutrit sign switch verified in both KL orientations; cubic moment gap {flat_cubic - product_cubic:.9g}")


if __name__ == "__main__":
    check_random_probes()
    check_fourier_is_not_always_optimal_at_fixed_spectrum()
    check_finite_turn()
