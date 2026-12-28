"""Validate the Fejér grid coherent readout for finite-spin tomography."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from functools import lru_cache
from math import ceil, comb, fsum, pi, sqrt

import numpy as np
from scipy.special import gammaln, xlog1py, xlogy


@lru_cache(maxsize=None)
def quadrature(order):
    """Fejér-I nodes, expressed in polar angle, and weights for dx on [0,1]."""
    theta = (np.arange(order) + 0.5) * pi / order
    frequencies = 2 * np.arange(1, (order - 1) // 2 + 1)
    weights = (1 - np.cos(np.outer(theta, frequencies)) @ (2 / (frequencies**2 - 1))) / order
    assert np.all(weights > 0)
    np.testing.assert_allclose(fsum(weights), 1, atol=2e-15)
    return theta, np.sin(theta / 2)**2, weights


def cut_values(displacements, radius):
    """Use a C² quintic transition across the outside unit angular strip."""
    transition = np.clip(radius - np.abs(displacements), 0, 1)
    return transition**3 * (10 - 15 * transition + 6 * transition**2)


def polar_grid(two_j, oversampling, radius):
    """Return all enclosing support intervals, including exact count data."""
    order = ceil(oversampling * sqrt(two_j))
    centers, points, weights = quadrature(order)
    sites = np.arange(two_j + 1)
    angles = 2 * np.arcsin(np.sqrt(sites / two_j))
    lo = np.searchsorted(angles, centers - radius / sqrt(two_j), side="right")
    hi = np.searchsorted(angles, centers + radius / sqrt(two_j), side="left")
    return centers, points, weights, sites, angles, lo, hi


@lru_cache(maxsize=None)
def dimensions(two_j, oversampling, radius):
    if not two_j:
        return 1
    _, _, _, _, _, lo, hi = polar_grid(two_j, oversampling, radius)
    return int(np.sum(hi - lo))


def binomial(sites, two_j, log_choose, point):
    return np.exp(log_choose + xlogy(sites, point) + xlog1py(two_j - sites, -point))


def spin_readout(two_j, oversampling, radius, dense=False):
    """Return Pauli Fisher trace loss beyond the unrestricted spin loss."""
    if two_j == 0:
        return 0., 0.
    j = two_j / 2
    dimension = two_j + 1
    centers, points, weights, sites, angles, lo, hi = polar_grid(two_j, oversampling, radius)
    log_choose = gammaln(dimension) - gammaln(sites + 1) - gammaln(dimension - sites)

    normalization = np.zeros(dimension)
    windows = []
    for theta, x, weight, first, last in zip(centers, points, weights, lo, hi):
        if last <= first:
            continue
        support = slice(first, last)
        amplitudes = np.sqrt(binomial(sites[support], two_j, log_choose[support], x))
        cutoff = cut_values((angles[support] - theta) * sqrt(two_j), radius)
        values = sqrt(dimension * weight) * amplitudes * cutoff
        normalization[support] += values**2
        windows.append((support, values, x, weight, cutoff))
    assert min(normalization) > 0

    weights_m = sites - j
    ladder = np.sqrt((j - weights_m[:-1]) * (j + weights_m[:-1] + 1))
    frame = []
    losses = []
    tangent_bounds = []
    coverage = np.zeros(dimension)
    for support, values, x, weight, cutoff in windows:
        taper = values / np.sqrt(normalization[support])
        squared = taper**2
        mass = fsum(squared)
        if not mass:
            continue
        size = support.stop - support.start
        z = squared @ weights_m[support] / mass
        plus = (taper[1:] * taper[:-1]) @ ladder[support.start:support.stop - 1] / mass
        mean = z*z + plus*plus
        assert mean <= j*j + 1e-9 * dimension
        losses.append(mass * (j*j - mean))
        coverage[support] += squared
        if dense:
            indices = np.arange(size)
            dft = np.exp(2j * pi * np.outer(indices, indices) / size) / sqrt(size)
            vectors = np.zeros((dimension, size), dtype=complex)
            vectors[support] = taper[:, None] * dft
            frame.append(vectors)

            # The spin Hamiltonian along the coherent center has equal
            # quadratic forms in this direct expectation and difference basis.
            direction_expectation = (2*x-1)*z + 2*sqrt(x*(1-x))*plus
            energy = mass * (j - direction_expectation)
            envelope = np.zeros(dimension)
            envelope[support] = cutoff / np.sqrt(normalization[support])
            edge_weight = x * (two_j - sites[:-1]) * binomial(
                sites[:-1], two_j, log_choose[:-1], x
            )
            transformed = dimension * weight * (edge_weight @ np.diff(envelope)**2)
            np.testing.assert_allclose(energy, transformed, atol=2e-12)
            tangent_bounds.append(2*j*transformed)
    np.testing.assert_allclose(coverage, 1, atol=4e-15, rtol=0)
    excess = 4 * fsum(losses) / dimension
    if dense:
        assert fsum(losses) <= fsum(tangent_bounds) + 2e-11
        vectors = np.hstack(frame)
        np.testing.assert_allclose(vectors @ vectors.conj().T, np.eye(dimension), atol=1e-13)
        plus = np.diag(ladder, -1)
        operators = np.array([plus + plus.T, (plus - plus.T) / 1j, 2 * np.diag(weights_m)])
        scores = np.einsum("im,aij,jm->am", vectors.conj(), operators, vectors).real
        probabilities = np.sum(np.abs(vectors)**2, axis=0)
        info = fsum(np.sum(scores**2, axis=0) / probabilities) / dimension
        np.testing.assert_allclose(excess, 4*j*j - info, atol=2e-11)
    return excess, np.max(abs(normalization - 1))


def copies(n, oversampling, radius):
    """Use integer Schur multiplicities for the Fisher average and outcome cap."""
    dimension = 2**n
    previous, mass, omitted, outcome_count = 0, 0, 0, 0
    excess_terms = []
    deficit_terms = []
    for k in range(n // 2 + 1):
        two_j = n - 2*k
        choose = comb(n, k)
        multiplicity = choose - previous
        exact_weight = (two_j + 1) * multiplicity
        mass += exact_weight
        probability = exact_weight / dimension
        previous = choose
        outcome_count += multiplicity * dimensions(two_j, oversampling, radius)
        deficit_terms.append(probability * 2 * two_j)
        if probability < 1e-22:
            omitted += exact_weight
            continue
        excess, _ = spin_readout(two_j, oversampling, radius)
        excess_terms.append(probability * excess)
    assert mass == dimension
    assert n*n * (omitted / dimension) < 1e-11
    return ((outcome_count + dimension - 1) // dimension,
            outcome_count / dimension, fsum(excess_terms) / fsum(deficit_terms))


def main():
    for order in range(1, 31):
        _, points, weights = quadrature(order)
        for degree in range(order):
            np.testing.assert_allclose(weights @ points**degree, 1/(degree+1), atol=2e-15)
    for oversampling, radius in [(0.8, 4), (1.5, 6), (2., 8)]:
        for two_j in range(1, 30):
            spin_readout(two_j, oversampling, radius, dense=True)
    print("465 Fejér moment checks and 87 dense spin Fisher and energy checks passed.")
    for a, r in [(0.8, 4), (1.5, 6), (1.8, 7), (2., 8)]:
        print(f"oversampling={a:.2f}, radius={r}", flush=True)
        for two_j in (64, 256, 1024, 4096, 16384):
            excess, rowerror = spin_readout(two_j, a, r)
            count = dimensions(two_j, a, r) / (two_j + 1)
            print(f"  2j={two_j:5}: effects/D={count:.7f}, excess ratio={excess/(2*two_j):.9g}, "
                  f"max row norm error={rowerror:.6g}")
        for n in (128, 1024, 4096):
            budget, count, excess = copies(n, a, r)
            print(f"  n={n:4}: ancilla dimension={budget:2}, effects/D={count:.7f}, excess ratio={excess:.9g}",
                  flush=True)


if __name__ == "__main__":
    main()
