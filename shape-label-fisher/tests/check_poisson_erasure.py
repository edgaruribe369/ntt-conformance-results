"""Compute Poissonized ordered Charlier variances via count distributions."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import numpy as np
from scipy.special import eval_genlaguerre, gammaln


def charlier_amplitudes(dimension, mean, cutoff):
    """Poisson-weighted orthonormal Charlier polynomials on integer sites."""
    # Normalized Charlier functions are displacement-matrix elements.
    # The equivalent Laguerre form avoids loss of orthogonality from
    # forward recurrence in polynomial degree far into the tails.
    sites = np.arange(cutoff + 1)[:, None]
    degrees = np.arange(dimension)[None, :]
    lesser = np.minimum(sites, degrees)
    greater = np.maximum(sites, degrees)
    difference = greater - lesser
    laguerre = eval_genlaguerre(lesser, difference, mean)
    sign = np.where((sites < degrees) & (difference % 2 == 1), -1., 1.)
    log_prefactor = (-mean + difference * np.log(mean)
                     + gammaln(lesser + 1) - gammaln(greater + 1)) / 2
    with np.errstate(divide="ignore"):
        amplitude = sign * np.sign(laguerre) * np.exp(log_prefactor + np.log(np.abs(laguerre)))
    return amplitude


def count_law(probabilities):
    law = np.zeros(len(probabilities) + 1)
    law[0] = 1.
    for j, inclusion in enumerate(probabilities, 1):
        law[1:j+1] = (1-inclusion) * law[1:j+1] + inclusion * law[:j]
        law[0] *= 1-inclusion
    return law


def poisson_erasure(dimension, copies):
    mean = copies / dimension
    edge = (np.sqrt(mean) + np.sqrt(dimension))**2
    cutoff = int(np.ceil(edge + 14 * np.sqrt(edge) + 20))
    amplitude = charlier_amplitudes(dimension, mean, cutoff)
    np.testing.assert_allclose(amplitude.T @ amplitude, np.eye(dimension), atol=2e-10)
    prefix = np.zeros((dimension, dimension))
    ordered_means = np.zeros(dimension)
    for row in amplitude[:-1]:
        prefix += np.outer(row, row)
        probabilities = np.clip(np.linalg.eigvalsh(prefix), 0, 1)
        tail_ranks = np.cumsum(count_law(probabilities))[:-1][::-1]
        ordered_means += tail_ranks
    expected_sum = copies + dimension * (dimension - 1) / 2
    np.testing.assert_allclose(sum(ordered_means), expected_sum, atol=2e-7, rtol=0)
    # The trace of the squared multiplication operator in degrees 0,...,d-1.
    degrees = np.arange(dimension)
    expected_sum_sq = np.sum((mean + degrees)**2 + mean * (2 * degrees + 1))
    variances = expected_sum_sq - np.sum(ordered_means**2)
    assert variances > 0
    return dimension * variances / (copies * (dimension**2 - 1))


if __name__ == "__main__":
    for d in (4, 8, 16, 32, 64):
        # Poisson length variance adds E[(N-E N)^2]/d to the sum of row variances.
        # Remove it to center the vector by the realized length.
        penalty = poisson_erasure(d, d**2) - 1 / (d**2 - 1)
        assert penalty > 0
        print(f"d={d}, Poisson mean={d**2}: centered label deficit / ideal scale {penalty:.8f}")
