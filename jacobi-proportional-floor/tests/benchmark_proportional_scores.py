"""Seeded check using Jacobi shapes and radial score quadrature."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from argparse import ArgumentParser
from math import sqrt

import numpy as np
from scipy.linalg import eigvalsh_tridiagonal

from check_proportional_floor import closed_covariances, score_floor


def spectra(rng, rank, m, p, samples):
    index = np.arange(1, rank + 1)
    odd = rng.beta((p - index + 1) / 2, (m - p - index + 1) / 2,
                   size=(samples, rank))
    even = np.zeros((samples, rank))
    even[:, :-1] = rng.beta((rank - index[:-1]) / 2,
                            (m - rank - index[:-1] + 1) / 2,
                            size=(samples, rank - 1))
    prev_even = np.column_stack((np.zeros(samples), even[:, :-1]))
    prev_odd = np.column_stack((np.zeros(samples), odd[:, :-1]))
    diagonal = odd + (1 - prev_odd - odd) * prev_even
    edge = np.sqrt((odd * (1 - odd) * (1 - prev_even) * even)[:, :-1])
    return np.asarray([eigvalsh_tridiagonal(a, e, check_finite=False)
                       for a, e in zip(diagonal, edge)])


def angular_expectation(shape_factor, exponent, order):
    """Compute the exact Dirichlet moment series truncated at fixed order."""
    rank = shape_factor.shape[1]
    shift = (shape_factor[:, -1:] + shape_factor[:, :1]) / 2
    d = shape_factor / shift - 1
    powers = [np.zeros(len(d))]
    powers.extend(np.sum(d**j, axis=1) for j in range(1, order + 1))
    terms = [np.ones(len(d))]
    falling = rising = 1.0
    result = np.ones(len(d))
    for j in range(1, order + 1):
        terms.append(sum(powers[i] * terms[j - i] for i in range(1, j + 1)) / (2 * j))
        falling *= exponent - j + 1
        rising *= rank / 2 + j - 1
        result += falling * terms[j] / rising
    return shift[:, 0]**exponent * result


def radial_expectation(shape_factor, m, p, order):
    """Simpson quadrature with nodes scaled by the exact mode curvature."""
    rank = shape_factor.shape[1]
    alpha = rank * p / 2 - 1
    edge = (m - p - rank - 1) / 2
    lower = np.zeros((len(shape_factor), 1))
    upper = 1 / shape_factor[:, -1:]
    for _ in range(48):
        probe = (lower + upper) / 2
        slope = alpha / probe - edge * np.sum(
            shape_factor / (1 - probe * shape_factor), axis=1, keepdims=True
        )
        lower = np.where(slope > 0, probe, lower)
        upper = np.where(slope > 0, upper, probe)
    mode = (lower + upper) / 2
    ratio = shape_factor / (1 - mode * shape_factor)
    curvature = alpha / mode**2 + edge * np.sum(ratio**2, axis=1, keepdims=True)
    grid = np.linspace(-10, 10, order + 1)
    delta = grid[None, :] / np.sqrt(curvature)
    t = mode + delta
    valid = (t > 0) & (t * shape_factor[:, -1:] < 1)
    # Evaluate one quadrature node across all batches to bound memory.
    log_weight = np.full_like(t, -np.inf)
    for i, change in enumerate(delta.T):
        mask = valid[:, i]
        diff = change[mask, None]
        log_weight[mask, i] = (alpha * np.log1p(diff[:, 0] / mode[mask, 0])
                              + edge * np.sum(np.log1p(-diff * ratio[mask]), axis=1))
    n = np.arange(order + 1)
    weight = np.exp(log_weight) * np.where((n == 0) | (n == order), 1, 2 + 2 * (n % 2))
    weight /= weight.sum(axis=1, keepdims=True)
    t = np.where(valid, t, 1.0)
    gamma = p / m
    return mode[:, 0], np.sum(weight * np.sqrt(gamma / t), axis=1), np.sum(
        weight * np.sqrt(t / gamma), axis=1
    )


def center(values):
    return values - np.mean(values)


def run(rank, samples, rng):
    m = 4 * rank
    p = m // 2
    gamma, rho = p / m, rank / m
    eta, linear_floor, square_floor = score_floor(gamma, rho)
    variance_t, variance_h, cov = closed_covariances(gamma, rho)
    spectrum = spectra(rng, rank, m, p, samples)
    factor = spectrum / spectrum.mean(axis=1, keepdims=True)
    mode, inv_root, root = radial_expectation(factor, m, p, 96)
    jminus = angular_expectation(factor, -0.5, 36)
    jplus = angular_expectation(factor, 0.5, 36)
    quadrature_score = (1 - eta / rank) * inv_root * jminus + root * jplus
    score = rank**2 * center(quadrature_score)
    actual_t = rank * center(mode)
    angular_radius = center(np.sum(factor**2, axis=1))
    score_proxy = ((eta - 0.25) * actual_t
                   + angular_radius / 2
                   + center(actual_t**2))
    return (rank, m, np.var(actual_t, ddof=1), np.var(angular_radius, ddof=1),
            np.cov(actual_t, angular_radius)[0, 1], np.var(score, ddof=1),
            np.var(score_proxy, ddof=1),
            np.mean(score**3) / np.mean(score**2)**1.5,
            variance_t, variance_h, cov, linear_floor + square_floor)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, default=1600)
    parser.add_argument("--seed", type=int, default=14027)
    options = parser.parse_args()
    rng = np.random.default_rng(options.seed)
    print("r m Var_T Var_H Cov_TH actual_var proxy_var actual_skew limit_Traces_and_Score")
    for rank in (64, 128, 256):
        row = run(rank, options.samples, rng)
        print(*row[:2], *(f"{value:.6f}" for value in row[2:]))


if __name__ == "__main__":
    main()
