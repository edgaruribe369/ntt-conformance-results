"""Numerically audit coherent Gram multipliers and mixed-spin loss identities."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import comb, pi, sqrt

import numpy as np
from scipy.linalg import block_diag


def rectangular_gram(vectors):
    return vectors.conj().T @ vectors


def trace_norm(matrix):
    return np.linalg.svd(matrix, compute_uv=False).sum()


def spin_chart(power, z):
    """Coherent Gram on a single stereographic chart."""
    numerators = (1 + z.conj()[:, None] * z[None, :]) ** power
    normalization = (1 + abs(z) ** 2) ** (power / 2)
    return numerators / (normalization[:, None] * normalization[None, :])


def coherent_basis_block(power, z):
    exponents = np.arange(power + 1)
    amplitudes = np.sqrt(np.array([comb(power, r) for r in exponents], dtype=float))
    basis = amplitudes[:, None] * z[None, :] ** exponents[:, None]
    return basis / (1 + abs(z) ** 2)[None, :] ** (power / 2)


def unit_columns(rng, rows, cols):
    samples = rng.normal(size=(rows, cols)) + 1j * rng.normal(size=(rows, cols))
    return samples / np.linalg.norm(samples, axis=0)


def test_chart_inversion(rng):
    checks = 0
    for power in (10, 20, 40, 80):
        for multiplicity in (1, 2, 4):
            count = 3 * multiplicity
            chord_squared = 18 / power
            radius_sq = chord_squared / (4 - chord_squared)
            z = np.sqrt(radius_sq * rng.random(count)) * np.exp(2j * pi * rng.random(count))
            spin = spin_chart(power, z)
            np.testing.assert_allclose(
                spin, rectangular_gram(coherent_basis_block(power, z)), atol=2e-13
            )
            product_vectors = unit_columns(rng, multiplicity, count)
            gram = rectangular_gram(product_vectors)
            coherent_product_gram = gram * spin
            identity = np.eye(count)
            q = ((1 + radius_sq) / (1 - radius_sq)) ** power
            assert q * trace_norm(coherent_product_gram - identity) + 1e-12 >= trace_norm(
                gram - identity
            )
            assert trace_norm(gram - identity) + 1e-12 >= 2 * (count - multiplicity)

            for delta in (1, 3):
                arbitrary = rng.normal(size=(count, count)) + 1j * rng.normal(
                    size=(count, count)
                )
                assert trace_norm(arbitrary / spin) <= q * trace_norm(arbitrary) + 1e-12
                ratio = spin_chart(power + delta, z) / spin
                change_bound = (1 + radius_sq) ** delta - 1
                change_bound += 2 * (1 - (1 + radius_sq) ** (-delta / 2))
                assert trace_norm(arbitrary * (ratio - 1)) <= (
                    change_bound * trace_norm(arbitrary) + 1e-12
                )
                checks += 1
    print(f"{checks} coherent Gram, inverse multiplier, and band drift checks passed.")


def spin_operators(power):
    spin = power / 2
    weights = np.arange(power + 1) - spin
    ladder = np.diag(np.sqrt((spin - weights[:-1]) * (spin + weights[:-1] + 1)), -1)
    return ((ladder + ladder.T) / 2, (ladder - ladder.T) / (2j), np.diag(weights))


def spin_blocks(copies):
    operators = ([], [], [])
    bands = []
    location = 0
    for k in range(copies // 2 + 1):
        power = copies - 2 * k
        multiplicity = comb(copies, k) - (comb(copies, k - 1) if k else 0)
        width = multiplicity * (power + 1)
        bands.append((power / 2, multiplicity, slice(location, location + width)))
        for axis, matrix in zip(operators, spin_operators(power)):
            axis.append(np.kron(np.eye(multiplicity), matrix))
        location += width
    return [block_diag(*axis) for axis in operators], bands


def test_cross_spin(rng):
    count = 0
    for copies in range(2, 7):
        ops, sectors = spin_blocks(copies)
        dimension = 2**copies
        gaussian = rng.normal(size=(dimension, dimension)) + 1j * rng.normal(
            size=(dimension, dimension)
        )
        basis, _ = np.linalg.qr(gaussian)
        scores = np.array([np.einsum("ki,ki->i", basis.conj(), op @ basis).real for op in ops])
        lengths = np.linalg.norm(scores, axis=0)
        spins = np.array([j for j, _, _ in sectors])
        probs = np.array([np.sum(abs(basis[indices]) ** 2, axis=0) for _, _, indices in sectors])
        a = spins @ probs
        second = spins**2 @ probs
        variance = second - a**2
        q = second - lengths**2
        np.testing.assert_allclose(q, variance + (a + lengths) * (a - lengths), atol=1e-13)
        assert np.all(variance >= -1e-13)
        expected = sum((2 * j + 1) * m * j for j, m, _ in sectors) / dimension
        ideal = 3 * copies
        defect = ideal - 4 * np.mean(lengths**2)
        np.testing.assert_allclose(defect / 4, expected + np.mean(q), atol=1e-13)

        squared_diff = []
        for i in range(dimension):
            direction = scores[:, i] / lengths[i]
            projected = np.zeros(dimension, dtype=complex)
            kept = 0.0
            for j, multiplicity, indices in sectors:
                if abs(j - a[i]) > 1:
                    continue
                operator = sum(x * ax for x, ax in zip(direction, spin_operators(int(2 * j))))
                _, eigvecs = np.linalg.eigh(operator)
                top = eigvecs[:, -1]
                shaped = basis[indices, i].reshape(multiplicity, -1)
                projected[indices] = np.outer(shaped @ top.conj(), top).ravel()
                kept += np.linalg.norm(shaped) ** 2
            norm = np.linalg.norm(projected)
            assert norm > 0
            squared_distance = np.linalg.norm(projected / norm - basis[:, i]) ** 2
            squared_diff.append(squared_distance)
            assert squared_distance <= 2 * (1 - kept + a[i] - lengths[i]) + 2e-13
        count += len(squared_diff)

        width = 0.8
        distances = abs(spins[:, None] - a[None, :])
        theoretical = np.mean(np.sum(probs * np.minimum(1, distances / width), axis=0))
        geometric_leakage = []
        for offset in np.linspace(0, width, 2048, endpoint=False):
            labels_v = np.floor((a - offset) / width)
            labels_j = np.floor((spins - offset) / width)
            geometric_leakage.append(np.mean(np.sum(
                probs * (labels_j[:, None] != labels_v[None, :]), axis=0
            )))
        np.testing.assert_allclose(np.mean(geometric_leakage), theoretical, atol=5e-4)
        assert theoretical <= sqrt(np.mean(q)) / width + 1e-13

    print(f"{count} projected-vector and 5 random-offset Schur band checks passed.")


def constants():
    ratios = []
    for power in (20, 40, 100, 1000):
        squared_radius = 18 / power
        count_bound = int(16 / squared_radius)
        q_inverse = (1 - 9 / power) ** power
        bound = (1 - count_bound / (power + 1)) ** 2 * q_inverse**2 / 2
        ratios.append(f"N={power}: {bound:.6g}")
    print("Certified sector ratio excess example bounds: " + ", ".join(ratios))


if __name__ == "__main__":
    generator = np.random.default_rng(20261228)
    test_chart_inversion(generator)
    test_cross_spin(generator)
    constants()
