"""Independent checks for a twofold-overlapping Fourier spin measurement."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import math
import numpy as np


def windows(two_j):
    """Return supports and samples of each cosine window in the pole chart."""
    indices = np.arange(two_j + 1)
    j = two_j / 2
    second_moment = 1 / 3 - 2 / math.pi**2
    gradient_energy = math.pi**2 / 4
    beta = (second_moment / gradient_energy)**0.25
    chart = beta * math.sqrt(j + 1) * (
        np.arcsin((indices - j) / (j + 1)) + math.asin(j / (j + 1))
    )
    for anchor in range(math.ceil(chart[-1]) + 1):
        first = np.searchsorted(chart, anchor - 1, side="right")
        last = np.searchsorted(chart, anchor + 1, side="left")
        if first < last:
            support = slice(first, last)
            g = np.cos(np.pi / 2 * (chart[support] - anchor))
            yield anchor, support, g


def model(two_j, check_matrix=False):
    """Return conditional trace and actual nonzero frame size for each spin."""
    j = two_j / 2
    dim = two_j + 1
    z = np.arange(dim) - j
    f = np.sqrt((j - z[:-1]) * (j + z[:-1] + 1))
    count, fisher = 0, 0.0
    partition = np.zeros(dim)
    columns = []
    for _, support, g in windows(two_j):
        weight = g @ g
        mean_z = (g**2 @ z[support]) / weight
        mean_xy = (g[:-1] * g[1:]) @ f[support.start:support.stop - 1] / weight
        count += len(g)
        fisher += 4 * weight * (mean_z**2 + mean_xy**2) / dim
        partition[support] += g**2
        if check_matrix:
            n = len(g)
            dft = np.exp(2j * np.pi * np.outer(np.arange(n), np.arange(n)) / n)
            block = np.zeros((dim, n), dtype=complex)
            block[support, :] = g[:, None] * dft / math.sqrt(n)
            columns.append(block)
    np.testing.assert_allclose(partition, 1, atol=2e-15)
    assert count <= 2 * dim
    assert -1e-10 <= fisher <= 4 * j**2 + 1e-8
    if check_matrix:
        v = np.hstack(columns)
        np.testing.assert_allclose(v @ v.conj().T, np.eye(dim), atol=2e-14)
        plus = np.diag(f, -1)
        operators = np.array([plus + plus.T, (plus - plus.T) / 1j, 2 * np.diag(z)])
        scores = np.einsum("ik,aij,jk->ak", v.conj(), operators, v)
        weights = np.sum(np.abs(v)**2, axis=0)
        observed = np.sum(np.abs(scores)**2 / weights) / dim
        np.testing.assert_allclose(observed, fisher, atol=2e-13)
    return fisher, count


def copies(n):
    """Compute unconditional trace using exactly normalized integer weights."""
    dimension = 2**n
    mass = 0
    actual, optimal = [], []
    binomial_previous = 0
    for b in range(n // 2 + 1):
        two_j = n - 2 * b
        binomial = math.comb(n, b)
        multiplicity = binomial - binomial_previous
        binomial_previous = binomial
        integer_weight = multiplicity * (two_j + 1)
        mass += integer_weight
        probability = integer_weight / dimension
        if probability < 1e-22:
            continue
        actual.append(probability * model(two_j)[0])
        optimal.append(probability * two_j**2)
    assert mass == dimension
    return math.fsum(actual), math.fsum(optimal)


if __name__ == "__main__":
    for two_j in range(31):
        model(two_j, check_matrix=True)
    print("31 dense frame and spin-operator comparisons passed.")
    for two_j in (32, 128, 512, 2048, 8192):
        value, count = model(two_j)
        print(f"j={two_j/2:7.1f}: frame {count}/{2*(two_j+1)}, "
              f"excess trace deficit per j {(two_j**2-value)/(two_j/2):.8f}")
    for n in (2, 8, 32, 128, 512, 1024):
        actual, optimal = copies(n)
        print(f"n={n:4}: fractions {actual/(3*n):.8f} vs {optimal/(3*n):.8f}, "
              f"normalized excess deficit {(optimal-actual)/math.sqrt(n):.8f}")
