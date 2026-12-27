"""Independent validation for depolarized qudit probes with reference erasure."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import atanh, exp, log1p, sqrt

import numpy as np


def isometry(dimension, rank, rng):
    raw = rng.normal(size=(dimension, rank)) + 1j * rng.normal(size=(dimension, rank))
    return np.linalg.qr(raw)[0]


def columns(dimension, rank, fourier):
    if fourier:
        row = np.arange(dimension)[:, None]
        col = np.arange(rank)[None, :]
        return np.exp(2j * np.pi * row * col / dimension) / sqrt(dimension)
    return np.eye(dimension)[:, :rank]


def information(basis, weights, a, z, survival):
    """Compute SLD and BKM directly in the center output eigenbasis."""
    dimension, rank = basis.shape
    amplitudes = basis * np.sqrt(weights)
    psi = amplitudes.ravel()
    joint = psi[:, None] * psi.conj()[None, :]
    same_coordinate = np.equal.outer(np.repeat(np.arange(dimension), rank),
                                     np.repeat(np.arange(dimension), rank))
    diagonal_blocks = joint * same_coordinate
    center = np.tile(weights / dimension, dimension)
    perturbation = z * (joint - diagonal_blocks) + a * (diagonal_blocks - np.diag(center))

    modes_left = center[:, None]
    modes_right = center[None, :]
    sld_kernel = 2 / (modes_left + modes_right)
    close = np.abs(modes_left - modes_right) <= 1e-11 * (modes_left + modes_right)
    bkm_kernel = sld_kernel.copy()
    np.divide(np.log(modes_left) - np.log(modes_right), modes_left - modes_right,
              out=bkm_kernel, where=~close)

    marginal = amplitudes @ amplitudes.conj().T
    diagonal = np.diag(np.diag(marginal))
    drop = z * (marginal - diagonal) + a * (diagonal - np.eye(dimension) / dimension)
    erased_information = dimension * np.square(np.abs(drop)).sum()
    kept_information = np.array([np.sum(np.square(np.abs(perturbation)) * kernel)
                                 for kernel in (sld_kernel, bkm_kernel)])
    return survival * kept_information + (1 - survival) * erased_information


def sld_vertices(dimension, rank, survival):
    retained_total = survival * rank + (1 - survival) / rank
    population_coordinate = dimension * (survival + (1 - survival) / rank) - 1
    coherence_coordinate = dimension * survival * (rank - 1)
    population_fourier = survival * (rank - 1)
    coherence_fourier = dimension * retained_total - 1 - population_fourier
    return np.array([[dimension - 1, 0], [0, dimension - 1],
                     [population_coordinate, coherence_coordinate],
                     [population_fourier, coherence_fourier]])


def derivative_bkm(u):
    """Derivative of the retained rank-two BKM sum as a function of spectral imbalance."""
    if u < 1e-3:
        return -sum(2 * n * u ** (n - 1) / ((2 * n - 1) * (2 * n + 1))
                    for n in range(1, 10))
    x = sqrt(u)
    value = atanh(x)
    return -value / x + (1 - u) * (x / (1 - u) - value) / (2 * x ** 3)


def optimal_imbalance(a, z, dimension, survival):
    """Solve the strictly concave scalar problem, when entanglement is useful."""
    if a * a >= z * z:
        retained = survival * z * z
        lost = (1 - survival) * a * a
    else:
        retained = survival * (a * a + (dimension - 1) * z * z)
        lost = dimension * (1 - survival) * z * z
    if retained == 0:
        return 1.0
    if lost / 2 <= 2 * retained / 3:
        return 0.0
    lower, upper = 0.0, 1.0 - 1e-13
    for _ in range(60):
        middle = (lower + upper) / 2
        if retained * derivative_bkm(middle) + lost / 2 > 0:
            lower = middle
        else:
            upper = middle
    return (lower + upper) / 2


def small_survival(survival):
    """Solve in log space and return the exact gain without subtracting near-unity values."""
    lo, hi = -2 / survival, -0.5 / survival
    for _ in range(80):
        log_q = (lo + hi) / 2
        q = exp(log_q)
        odds = log1p(-q) - log_q
        ratio = 1 - 2 * q
        slope = survival * ((1 - 2 * q + 2 * q * q) * odds / ratio ** 2 - 1 / ratio)
        slope += (1 - survival) * (-1 + 2 * q)
        if slope > 0:
            lo = log_q
        else:
            hi = log_q
    log_q = (lo + hi) / 2
    q = exp(log_q)
    gain = (2 * survival * q * (1 - q) * (log1p(-q) - log_q) / (1 - 2 * q)
            + (1 - survival) * (-2 * q + 2 * q * q))
    return q, gain


def main():
    rng = np.random.default_rng(711)
    sld_checks = bkm_checks = 0
    worst_sld = worst_bkm = 0.0
    for dimension in range(2, 10):
        for rank in range(2, dimension + 1):
            for survival in (0.0, 0.10, 0.25, 0.40, 0.65, 1.0):
                vertices = sld_vertices(dimension, rank, survival)
                for a, z in ((1., 0.), (1., .5), (1., 1.), (.3, 1.), (0., 1.)):
                    directional = np.array([a * a, z * z])
                    bound = np.max(vertices @ directional)
                    for index, actual_rank in enumerate((1, 1, rank, rank)):
                        state = columns(dimension, actual_rank, bool(index % 2))
                        actual = information(state, np.ones(actual_rank) / actual_rank,
                                             a, z, survival)[0]
                        assert abs(actual - vertices[index] @ directional) < 5e-11
                    for _ in range(5):
                        state = isometry(dimension, rank, rng)
                        weights = rng.dirichlet(np.full(rank, .35))
                        actual = information(state, weights, a, z, survival)[0]
                        worst_sld = max(worst_sld, actual - bound)
                        assert actual <= bound + 5e-11
                        sld_checks += 1
                    if rank != 2 or survival < .10:
                        continue
                    u = optimal_imbalance(a, z, dimension, survival)
                    chosen = columns(dimension, 2 if u < 1 else 1, abs(z) > abs(a))
                    weights = np.array([(1 + sqrt(u)) / 2, (1 - sqrt(u)) / 2])
                    if u == 1:
                        weights = weights[:1]
                    optimum = information(chosen, weights, a, z, survival)[1]
                    for _ in range(12):
                        state = isometry(dimension, 2, rng)
                        weights = rng.dirichlet(np.array([.55, .55]))
                        actual = information(state, weights, a, z, survival)[1]
                        worst_bkm = max(worst_bkm, actual - optimum)
                        assert actual <= optimum + 5e-11
                        bkm_checks += 1

    for survival in (.08, .05, .03, .02):
        q, gain = small_survival(survival)
        predicted_q = exp(-1 / survival)
        predicted_gain = 2 * survival * predicted_q
        assert abs(q / predicted_q - 1) < .015
        assert abs(gain / predicted_gain - 1) < .015
        print(f"survival {survival:.2f}: q={q:.10g}, normalized BKM gain={gain:.10g}")

    print(f"{sld_checks} random erasure-probe SLD bounds checked; max excess {worst_sld:.3g}")
    print(f"{bkm_checks} random rank-two BKM bounds checked; max excess {worst_bkm:.3g}")


if __name__ == "__main__":
    main()
