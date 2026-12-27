"""Validate exact Schmidt-rank optimization in the flagged-reference model."""

# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar


def coefficients(d, a, z, eta):
    """Write the optimum over orientations as d(A T+B U+C)."""
    if a * a >= z * z:
        return eta * z * z, (1 - eta) * a * a, eta * (a * a - z * z) - a * a / d
    return (
        eta * (z * z + (a * a - z * z) / d),
        (1 - eta) * z * z,
        ((1 - eta) * (a * a - z * z) - a * a) / d,
    )


def mean_kernel(weights, mode):
    left = weights[:, None]
    right = weights[None, :]
    if mode == "SLD":
        return 2 * left * right / (left + right)
    delta = left - right
    values = 2 * left * right / (left + right)
    np.divide(
        left * right * (np.log(left) - np.log(right)),
        delta,
        out=values,
        where=np.abs(delta) > 2e-8 * (left + right),
    )
    return values


def information(columns, schmidt, a, z, eta, mode):
    """Direct matrix-Hessian information on both physical flag branches."""
    d, rank = columns.shape
    psi = (columns * np.sqrt(schmidt)).reshape(-1)
    state = np.outer(psi, psi.conj()).reshape(d, rank, d, rank)
    diagonal = state * np.eye(d)[:, None, :, None]
    tangent = z * (state - diagonal) + a * (
        diagonal - np.kron(np.eye(d) / d, np.diag(schmidt)).reshape(state.shape)
    )
    retained = np.tile(schmidt, d) / d
    kernel = mean_kernel(retained, mode)
    hessian = kernel / (retained[:, None] * retained[None, :])
    joint = np.sum(np.abs(tangent.reshape(d * rank, d * rank)) ** 2 * hessian)
    erased = np.trace(tangent, axis1=1, axis2=3)
    return eta * joint + (1 - eta) * d * np.vdot(erased, erased).real


def kappa_derivative(q, rank):
    def integrand(t):
        return t * (1 - t) * (1 - rank * t) / (1 + t * q) ** 2

    return quad(integrand, 0, 1, epsabs=1e-13)[0]


def critical_ratio(rank):
    if rank == 2:
        return 4 / 3, 0.0
    top = 2.0
    while kappa_derivative(top, rank) < 0:
        top *= 2
    q = brentq(kappa_derivative, 0, top, args=(rank,), xtol=1e-12)
    integral = quad(lambda t: t * (1 - t) / (1 + t * q), 0, 1, epsabs=1e-13)[0]
    return 2 * rank * (q + rank) * integral, q


def imbalanced_weights(rank, log_ratio):
    small_ratio = np.exp(-log_ratio)
    normalizer = 1 + (rank - 1) * small_ratio
    return np.array([1, *(rank - 1) * [small_ratio]]) / normalizer


def optimized(d, rank, a, z, eta, mode):
    A, B, C = coefficients(d, a, z, eta)
    if rank == 1 or A == 0:
        return d * (A + B + C), np.ones(1)
    if mode == "SLD":
        if B >= rank * A:
            return d * (A + B + C), np.ones(1)
        return d * (rank * A + B / rank + C), np.full(rank, 1 / rank)

    kappa, q = critical_ratio(rank)
    if B <= kappa * A:
        return d * (rank * A + B / rank + C), np.full(rank, 1 / rank)

    def cost(log_ratio):
        schmidt = imbalanced_weights(rank, log_ratio)
        return -(A * mean_kernel(schmidt, "BKM").sum() + B * (schmidt @ schmidt))

    answer = minimize_scalar(
        cost, bounds=(np.log1p(q), min(600.0, 4 * B / A + 30)), method="bounded"
    )
    return d * (-answer.fun + C), imbalanced_weights(rank, answer.x)


def test():
    rng = np.random.default_rng(671241)
    count = 0
    largest_excess = 0.0
    for d in range(2, 9):
        row = np.arange(d)
        fourier = np.exp(2j * np.pi * row[:, None] * row / d) / np.sqrt(d)
        for rank in range(1, d + 1):
            for a, z in [(0.0, 1.0), (1.0, 0.0), (0.8, 0.6), (0.6, 0.8)]:
                for eta in [0.0, 0.2, 0.45, 0.65, 1.0]:
                    for mode in ["SLD", "BKM"]:
                        bound, witness_weights = optimized(d, rank, a, z, eta, mode)
                        witness_rank = len(witness_weights)
                        probe = (np.eye(d) if abs(a) >= abs(z) else fourier)[:, :witness_rank]
                        assert abs(information(probe, witness_weights, a, z, eta, mode) - bound) < 1e-10
                        for _ in range(3):
                            weights = rng.dirichlet(np.full(rank, 0.8))
                            values = rng.normal(size=(d, rank)) + 1j * rng.normal(size=(d, rank))
                            columns = np.linalg.qr(values)[0]
                            trial = information(columns, weights, a, z, eta, mode)
                            largest_excess = max(trial - bound, largest_excess)
                            assert trial <= bound + 1e-10
                            count += 1
    print(f"{count} independent random probes checked; largest excess {largest_excess:.3g}.")
    for rank in range(2, 9):
        kappa, q = critical_ratio(rank)
        print(f"Rank {rank:d}: BKM coefficient threshold={kappa:.9f}, q={q:.9f}")
    for eta in [0.30, 0.45]:
        for mode in ["SLD", "BKM"]:
            value, schmidt = optimized(3, 2, 0.0, 1.0, eta, mode)
            print(f"Qutrit coherence η={eta:.2f}, {mode}: J={value:.9f}, λ={schmidt}.")


if __name__ == "__main__":
    test()
