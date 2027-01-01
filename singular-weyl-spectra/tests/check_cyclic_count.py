#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Enumerate small invariant Lagrangians by reduced echelon matrices."""

from itertools import combinations, product

import numpy as np


def rref_subspaces(prime, dimension, subspace_dimension):
    """Yield each subspace exactly once as a row-space basis with its pivots."""
    for pivots in combinations(range(dimension), subspace_dimension):
        pivot_set = set(pivots)
        free = [
            (row, col)
            for row, pivot in enumerate(pivots)
            for col in range(pivot + 1, dimension)
            if col not in pivot_set
        ]
        template = np.zeros((subspace_dimension, dimension), dtype=np.int64)
        template[np.arange(subspace_dimension), pivots] = 1
        for entries in product(range(prime), repeat=len(free)):
            basis = template.copy()
            for (row, col), value in zip(free, entries):
                basis[row, col] = value
            yield basis, pivots


def companion(coefficients, prime):
    """Multiplication by t in F_p[t]/(t^n+coefficients[n-1]t^(n-1)+...)."""
    dimension = len(coefficients)
    matrix = np.eye(dimension, k=-1, dtype=np.int64)
    matrix[:, -1] = -np.asarray(coefficients) % prime
    return matrix


def count_compatible(prime, step):
    dimension = len(step)
    identity = np.eye(dimension, dtype=np.int64)
    zero = np.zeros_like(step)
    symplectic = np.block([[zero, -identity], [identity, zero]])
    lifted = np.block([[step, zero], [zero, step.T]])
    total = compatible = 0
    for basis, pivots in rref_subspaces(prime, 2 * dimension, dimension):
        if np.any((basis @ symplectic @ basis.T) % prime):
            continue
        total += 1
        image = basis @ lifted.T
        coordinates = image[:, pivots]
        if not np.any((image - coordinates @ basis) % prime):
            compatible += 1
    return total, compatible


def main():
    cases = [
        (3, (0,), 4),
        (3, (0, 0), 13),
        (3, (0, 0, 0), 40),
        (5, (0, 0), 31),
        # Over F_3, t^3+t=t(t^2+1), with residue field sizes 3 and 9.
        (3, (0, 1, 0), (1 + 3) * (1 + 9)),
        # Over F_5, t^2-2t=t(t-2) has two linear factors.
        (5, (0, -2), (1 + 5) ** 2),
    ]
    for prime, polynomial, expected in cases:
        step = companion(polynomial, prime)
        total, count = count_compatible(prime, step)
        expected_total = int(np.prod([prime**j + 1 for j in range(1, len(step) + 1)]))
        assert total == expected_total, (prime, polynomial, total)
        assert count == expected, (prime, polynomial, count)
        print(f"p={prime}, lower coefficients {polynomial}: {count} of {total} label spaces")


if __name__ == "__main__":
    main()
