"""Seeded conditional-score quadrature for two exact Haar controls."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from argparse import ArgumentParser

import numpy as np
from scipy.linalg import eigvalsh_tridiagonal

from check_spectral_control import refined_constants, symmetric_residual_components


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
    ), *(np.sum(weight * t**power, axis=1) for power in (1, 2, 3))


def center(values):
    return values - np.mean(values)


def benchmark(rank, samples, rng):
    m = 4 * rank
    p = m // 2
    gamma = p / m
    sigma2 = 2 * gamma * (1 - gamma) / (m + 2)
    inverse_mass = 1 - 23 / (20 * rank)
    first = (1 - inverse_mass) / (2 * gamma)
    second = (3 * inverse_mass - 1) / (4 * gamma**2)
    third = (-15 * inverse_mass + 3) / (8 * gamma**3)

    spectrum = spectra(rng, rank, m, p, samples)
    trace_mean = spectrum.mean(axis=1, keepdims=True)
    factor = spectrum / trace_mean
    shape = factor - 1
    radius = np.mean(shape**2, axis=1)
    skew_shape = np.mean(shape**3, axis=1)
    mode, inverse, root, t_mean, t_second, t_third = radial_expectation(factor, m, p, 96)
    sphere_inverse = angular_expectation(factor, -0.5, 36)
    sphere_root = angular_expectation(factor, 0.5, 36)
    score = inverse_mass * inverse * sphere_inverse + root * sphere_root

    angular_second = 2 * radius / (rank + 2)
    control1 = t_mean - gamma
    control2 = t_second * (1 + angular_second) - 2 * gamma * t_mean + gamma**2 - sigma2
    controlled = score - (first + third * sigma2 / 2) * control1 - second * control2 / 2

    angular_third = 8 * skew_shape / ((rank + 2) * (rank + 4))
    # At gamma=1/2 the marginal beta's third central moment is zero.
    control3 = (t_third * (1 + 3 * angular_second + angular_third)
                - 3 * gamma * t_second * (1 + angular_second)
                + 3 * gamma**2 * t_mean - gamma**3)
    taylor3 = score - first * control1 - second * control2 / 2 - third * control3 / 6

    taylor3_reweighted = taylor3 + 105 * control1 / (64 * rank**2) - 45 * control2 / (16 * rank)

    refined_first, refined_second, _ = map(float, refined_constants())
    refined = controlled - refined_first * control1 / rank**2 - refined_second * control2 / rank

    x = rank * center(mode)
    y = rank * center(radius)
    z = rank * center(skew_shape)
    proxy = (-2 * center(x**3) + 5 * x / 64 + 45 * y / 32 - 2 * z
             - 3 * center(x * y) - 3 * center(x**2) / 16)
    return (
        np.var(rank**2 * score, ddof=1),
        np.var(rank**3 * controlled, ddof=1),
        np.var(rank**3 * refined, ddof=1),
        np.var(rank**3 * taylor3, ddof=1),
        np.var(rank**3 * taylor3_reweighted, ddof=1),
        np.var(proxy, ddof=1),
        np.corrcoef(controlled, proxy)[0, 1],
    )


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, default=1600)
    parser.add_argument("--seed", type=int, default=14027)
    options = parser.parse_args()
    rng = np.random.default_rng(options.seed)
    print("r m r^4_original_variance r^6_controlled_variance r^6_refined_variance r^6_taylor3_variance r^6_taylor3_reweighted_variance proxy_variance correlation")
    for rank in (64, 128, 256, 512):
        print(rank, 4 * rank, *(f"{value:.6f}" for value in benchmark(rank, options.samples, rng)))
    print("Theoretical r^6 variance:", float(sum(symmetric_residual_components())))
    print("Theoretical refined r^6 variance:", float(refined_constants()[2]))
    print("Theoretical Taylor3 r^6 variance:", 37425 / 65536)


if __name__ == "__main__":
    main()
