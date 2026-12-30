"""Seeded Jacobi quadrature for balanced and vanishing-cubic beta controls."""

# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from argparse import ArgumentParser
from fractions import Fraction

import numpy as np
from scipy.linalg import eigvalsh_tridiagonal

from check_two_control_optimum import (
    optimal_cubic_constant,
    score_coefficient,
    special_mark_weights,
)


def draw_shapes(rank, samples, rng):
    """Sample the Jacobi tridiagonal using its independent beta entries."""
    ambient = 4 * rank
    moving = ambient // 2
    index = np.arange(1, rank + 1)
    odd = rng.beta((moving - index + 1) / 2, (ambient - moving - index + 1) / 2,
                   size=(samples, rank))
    even = np.zeros((samples, rank))
    even[:, :-1] = rng.beta((rank - index[:-1]) / 2,
                            (ambient - rank - index[:-1] + 1) / 2,
                            size=(samples, rank - 1))
    prev_even = np.column_stack((np.zeros(samples), even[:, :-1]))
    prev_odd = np.column_stack((np.zeros(samples), odd[:, :-1]))
    diagonal = odd + (1 - prev_odd - odd) * prev_even
    edge = np.sqrt((odd * (1 - odd) * (1 - prev_even) * even)[:, :-1])
    values = np.asarray([eigvalsh_tridiagonal(a, e, check_finite=False)
                         for a, e in zip(diagonal, edge)])
    return values / values.mean(axis=1, keepdims=True)


def angular_moment(factor, exponent, terms=36):
    """Sphere moments from the truncated Dirichlet generating series."""
    rank = factor.shape[1]
    middle = (factor[:, :1] + factor[:, -1:]) / 2
    shape = factor / middle - 1
    traces = [np.zeros(len(shape))]
    traces.extend(np.sum(shape**j, axis=1) for j in range(1, terms + 1))
    coefficients = [np.ones(len(shape))]
    falling = rising = 1.0
    value = np.ones(len(shape))
    for degree in range(1, terms + 1):
        coefficients.append(
            sum(traces[j] * coefficients[degree - j] for j in range(1, degree + 1))
            / (2 * degree)
        )
        falling *= exponent - degree + 1
        rising *= rank / 2 + degree - 1
        value += falling * coefficients[degree] / rising
    return (2 * middle[:, 0])**exponent * value


def radial_moments(factor, steps=96):
    """Integrate score terms and trace moments on a mode-centered Simpson grid."""
    rank = factor.shape[1]
    alpha = rank**2 - 1
    edge = (rank - 1) / 2
    lower = np.zeros((len(factor), 1))
    upper = 1 / factor[:, -1:]
    for _ in range(48):
        trial = (lower + upper) / 2
        slope = alpha / trial - edge * np.sum(
            factor / (1 - trial * factor), axis=1, keepdims=True
        )
        lower = np.where(slope > 0, trial, lower)
        upper = np.where(slope > 0, upper, trial)
    mode = (lower + upper) / 2
    ratio = factor / (1 - mode * factor)
    curvature = alpha / mode**2 + edge * np.sum(ratio**2, axis=1, keepdims=True)
    standardized = np.linspace(-10, 10, steps + 1)
    changes = standardized[None, :] / np.sqrt(curvature)
    nodes = mode + changes
    valid = (nodes > 0) & (nodes * factor[:, -1:] < 1)
    log_density = np.full_like(nodes, -np.inf)
    for index, changes_at_node in enumerate(changes.T):
        mask = valid[:, index]
        step = changes_at_node[mask, None]
        log_density[mask, index] = (
            alpha * np.log1p(step[:, 0] / mode[mask, 0])
            + edge * np.sum(np.log1p(-step * ratio[mask]), axis=1)
        )
    indexes = np.arange(steps + 1)
    simpson = np.where((indexes == 0) | (indexes == steps), 1, 2 + 2 * (indexes % 2))
    weights = np.exp(log_density) * simpson
    weights /= weights.sum(axis=1, keepdims=True)
    nodes = np.where(valid, nodes, 1.0)
    return [np.sum(weights * nodes**power, axis=1) for power in (-.5, .5, 1, 2)]


def center(values):
    return values - np.mean(values, axis=0)


def eval_rank(rank, samples, rng):
    gamma = Fraction(1, 2)
    rho = Fraction(1, 4)
    sigma2 = 1 / (8 * rank + 4)
    factor = draw_shapes(rank, samples, rng)
    inverse, root, first_t, second_t = radial_moments(factor)
    inverse *= angular_moment(factor, -0.5)
    root *= angular_moment(factor, 0.5)
    angular_second = 2 * np.mean((factor - 1)**2, axis=1) / (rank + 2)
    first = center(first_t)
    second = center(second_t * (1 + angular_second) - first_t)

    mark = 1 - Fraction(23, 20 * rank)
    f1, f2, f3 = [
        float(score_coefficient(gamma, mark, Fraction(1), degree))
        for degree in (1, 2, 3)
    ]
    score = center(float(mark) * inverse + root)
    balanced = score - (f1 + 3 * f3 * sigma2) * first - f2 * second
    refined = balanced - float(Fraction(14913, 32192)) * first / rank**2
    refined -= float(Fraction(37803, 8048)) * second / rank

    special = center(inverse / 5 + root)
    w1, w2 = map(float, special_mark_weights(gamma, rho, rank))
    updated = special - w1 * first - w2 * second
    return (
        np.var(rank**3 * balanced, ddof=1),
        np.var(rank**3 * refined, ddof=1),
        np.var(rank**4 * updated, ddof=1),
    )


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, default=1600)
    parser.add_argument("--seed", type=int, default=28071)
    args = parser.parse_args()
    rng = np.random.default_rng(args.seed)
    print("rank balanced_r6 adjusted_balanced_r6 special_mark_r8")
    for rank in (64, 128, 256, 512):
        row = eval_rank(rank, args.samples, rng)
        print(rank, *(f"{value:.8f}" for value in row))
    floor = 4 * optimal_cubic_constant(Fraction(1, 2), Fraction(1, 4))
    print(f"Predicted adjusted balanced r6 variance: {float(floor):.8f}")


if __name__ == "__main__":
    main()
