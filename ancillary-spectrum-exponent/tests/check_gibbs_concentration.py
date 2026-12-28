"""Check the Ising partition function and colored noncommuting trace bounds."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import comb, cosh, log

import numpy as np
from scipy.special import logsumexp

I2 = np.eye(2)
X = np.array([[0., 1.], [1., 0.]])
Z = np.diag([1., -1.])


def local_term(sites, factors):
    value = np.array([[1.]])
    for index in range(sites):
        value = np.kron(value, factors.get(index, I2))
    return value


def log_partition(energies, scale):
    return logsumexp(scale * energies) - log(len(energies))


def check_chains():
    beta, coupling, field = .7, 1., .6
    for sites in range(2, 9):
        entries = coupling * (-(sites - 1) + 2 * np.arange(sites))
        degeneracy = np.array([2 * comb(sites - 1, r) for r in range(sites)])
        diagonal = np.repeat(entries, degeneracy)
        exact = (sites - 1) * log(cosh(beta * coupling))
        np.testing.assert_allclose(log_partition(diagonal, -beta), exact, atol=1e-12)

        zero = np.zeros((2**sites, 2**sites))
        even = sum((-coupling * local_term(sites, {i: Z, i+1: Z})
                    for i in range(0, sites-1, 2)), start=zero)
        odd = sum((-coupling * local_term(sites, {i: Z, i+1: Z})
                   for i in range(1, sites-1, 2)), start=zero)
        transverse = -field * sum(local_term(sites, {i: X}) for i in range(sites))
        assert np.linalg.norm(even @ transverse - transverse @ even) > 0
        energies = np.linalg.eigvalsh(even + odd + transverse)
        split = [np.linalg.eigvalsh(group) for group in (even, odd, transverse)]
        for sample in (-.9, -.2, .15, .6, 1.2):
            target = log_partition(energies, sample)
            convex = sum(log_partition(group, 3 * sample) for group in split) / 3
            envelope = 1.5 * sample**2 * ((sites - 1)*coupling**2 + sites*field**2)
            assert target <= convex + 1e-11
            assert convex <= envelope + 1e-11
        if sites in (4, 6, 8):
            classical = log_partition(diagonal, -beta) / sites
            quantum = (beta * energies.mean() + log_partition(energies, -beta)) / sites
            print(f"m={sites}: Ising rate {classical:.9f}; transverse-field rate {quantum:.9f}")
    print("7 exact Ising partition and 35 noncommuting colored trace-bound checks passed.")


if __name__ == "__main__":
    check_chains()
