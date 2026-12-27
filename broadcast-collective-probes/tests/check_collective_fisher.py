"""Check signed-face probe information and the classical reverse simulation."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import comb

import numpy as np
from scipy.linalg import eigvalsh
from scipy.stats import norm


def uniform_variances(dimension, population):
    """Return basis and uniform-return variances on the signed face."""
    coherent_return = population / dimension
    return (
        population * (1.0 - population),
        coherent_return * (1.0 - coherent_return),
    )


def channel_pair(dimension, population, masses):
    """Limiting output and least-favorable input direction before normalization."""
    sigma_p, sigma_u = np.sqrt(uniform_variances(dimension, population))
    diagonal = np.diag(masses)
    vector = np.sqrt(masses)
    projector = np.outer(vector, vector)
    identity = np.eye(dimension)
    b = (1 - population) / (dimension - 1)
    level = population / b
    state = b * (identity + level * diagonal - projector)
    direction = (
        dimension * (sigma_p + sigma_u) * diagonal
        - sigma_p * identity
        - dimension * sigma_u * projector
    ) / (dimension - 1)
    return state, direction, level, b


def elementary_products(masses):
    """Coefficients of the elementary product polynomial."""
    coefficients = np.ones(1)
    for mass in masses:
        coefficients = np.convolve(coefficients, [1.0, mass])
    return coefficients


def polynomial_bound(dimension, masses, level, b):
    """Evaluate the independent polynomial expression for directional information."""
    population = level * b
    sigma_p, sigma_u = np.sqrt(uniform_variances(dimension, population))
    h = dimension * (sigma_p + sigma_u) / ((dimension - 1) * population)
    u = h * b + sigma_p / (dimension - 1)
    prefactor = u ** 2 / b
    e = elementary_products(masses)
    powers = level ** np.arange(dimension + 1, dtype=float)
    polynomial = np.dot(e, powers)
    logarithmic_derivative = np.dot(
        np.arange(1, dimension + 1) * e[1:], powers[:-1]
    ) / polynomial
    orders = np.arange(2, dimension + 1)
    coefficients = (
        dimension * orders * (orders - 2)
        + (orders - 1) * (orders - dimension) * level
    ) / (dimension + level)
    difference = prefactor * np.dot(coefficients * e[2:], powers[1:-1])
    result = 1.0 + difference / ((1.0 - logarithmic_derivative) * polynomial)
    normalized = np.array([
        dimension ** j * e_j / comb(dimension, j)
        for j, e_j in enumerate(e)
    ])
    assert np.all(normalized[:-1] >= normalized[1:] - 1e-12)
    return result


def reverse_data(base, direction, displacement):
    """Find classical weights and the quantum states that simulate both outputs."""
    eigenvalues, vectors = np.linalg.eigh(base)
    sqrt_base = (vectors * np.sqrt(eigenvalues)) @ vectors.T
    inv_sqrt_base = (vectors / np.sqrt(eigenvalues)) @ vectors.T
    label_scores, label_vectors = np.linalg.eigh(
        inv_sqrt_base @ direction @ inv_sqrt_base
    )
    factors = sqrt_base @ label_vectors
    weights = np.sum(factors * factors, axis=0)
    perturbed_weights = weights * (1.0 + displacement * label_scores)
    assert min(perturbed_weights) > 0.0
    states = np.einsum("ij,kj->jik", factors, factors) / weights[:, None, None]
    assert np.max(np.abs(np.einsum("i,ijk->jk", weights, states) - base)) < 4e-14
    assert np.max(np.abs(
        np.einsum("i,ijk->jk", perturbed_weights, states)
        - (base + displacement * direction)
    )) < 4e-14
    return float(np.dot(weights, label_scores * label_scores))


def bkm_information(base, direction):
    """Evaluate the relative-entropy Hessian from its spectral divided differences."""
    eigenvalues, vectors = np.linalg.eigh(base)
    difference = eigenvalues[:, None] - eigenvalues[None, :]
    logs = np.log(eigenvalues)
    kernel = np.divide(
        logs[:, None] - logs[None, :],
        difference,
        out=np.broadcast_to(1.0 / eigenvalues[:, None], difference.shape).copy(),
        where=np.abs(difference) > 1e-11,
    )
    rotated = vectors.T @ direction @ vectors
    return float(np.sum(kernel * rotated * rotated))


def shot_ratio(dimension, population):
    """Leading reference-free and Bell trial constants, before Gaussian quantiles."""
    sigma_p, sigma_u = np.sqrt(uniform_variances(dimension, population))
    variance_reference_free = (sigma_p / dimension + sigma_u) ** 2
    variance_bell = (1 + (dimension - 2) * (2 * population - 1)) / dimension ** 2
    return variance_reference_free, variance_bell


def main():
    rng = np.random.default_rng(20512026)
    comparisons = 0
    worst_polynomial = 0.0
    worst_reverse = 0.0
    for dimension in (3, 4, 5, 8, 11, 16, 21):
        for population in (0.5001, 0.6, 0.7, 0.75, dimension / (dimension + 1), 0.99):
            mass_vectors = [
                np.eye(dimension)[0],
                np.full(dimension, 1.0 / dimension),
            ]
            for concentration in (0.15, 0.55, 1.5, 7.0):
                mass_vectors.extend(rng.dirichlet(np.full(dimension, concentration), 25))
            for index, masses in enumerate(mass_vectors):
                state, direction, level, b = channel_pair(dimension, population, masses)
                assert eigvalsh(state)[0] > 0.0
                direct = float(np.trace(direction @ np.linalg.solve(state, direction)))
                assert direct <= 1.0 + 2e-12
                assert bkm_information(state, direction) <= direct + 2e-10
                polynomial = polynomial_bound(dimension, masses, level, b)
                reverse = reverse_data(state, direction, 1e-4)
                worst_polynomial = max(worst_polynomial, abs(polynomial - direct))
                worst_reverse = max(worst_reverse, abs(reverse - direct))
                assert abs(polynomial - direct) < 1e-11
                assert abs(reverse - direct) < 1e-11
                if index < 2:
                    assert abs(direct - 1.0) < 2e-12
                comparisons += 1

    three_free, three_bell = shot_ratio(3, 0.75)
    assert np.allclose([three_free, three_bell], [1.0 / 3.0, 1.0 / 6.0])
    print(f"{comparisons} pure probes checked across dimensions 3–21 and six population values")
    print(f"Largest polynomial discrepancy: {worst_polynomial:.3g}")
    print(f"Largest classical simulation information discrepancy: {worst_reverse:.3g}")
    print("Basis and full uniform probes attain the bound in every grid case")
    for dimension, population in ((3, 0.75), (4, 0.60), (8, 0.90)):
        free, bell = shot_ratio(dimension, population)
        cost_factor = (2 * norm.ppf(0.95)) ** 2
        print(
            f"d={dimension}, P={population:.2f}: reference-free/Bell factor {free / bell:.8f}; "
            f"limits of G^2 times uses at 5%/5%: {free * cost_factor:.8f}, {bell * cost_factor:.8f}"
        )


if __name__ == "__main__":
    main()
