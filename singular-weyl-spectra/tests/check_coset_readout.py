#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check the transverse-support prediction using the untwirled receiver matrices."""

from itertools import product

import numpy as np


def conditional_state(prime, step, effect):
    sites = len(step)
    basis = np.array(list(product(range(prime), repeat=sites)))
    radix = prime ** np.arange(sites - 1, -1, -1)
    dimension = prime**sites
    identity = np.eye(sites, dtype=int)
    left = pow(2, -1, prime) * (identity + step)
    right = pow(2, -1, prime) * (step - identity)
    result = np.zeros((dimension**2, dimension**2), dtype=complex)
    for relative in basis:
        alice = (basis + left @ relative) % prime @ radix
        bob = (basis + right @ relative) % prime @ radix
        indices = alice * dimension + bob
        result[np.ix_(indices, indices)] += effect.T / dimension
    return result


def partial_transpose(matrix, dimension):
    swapped = matrix.reshape((dimension,) * 4).transpose(0, 3, 2, 1)
    return swapped.reshape(dimension**2, dimension**2)


def check_coset_readout(prime, step, matrix, helper):
    """Separate the physical flags for the code span(e_2) and undo their shifts."""
    basis = np.array(list(product(range(prime), repeat=2)))
    dimension = prime**2
    half = pow(2, -1, prime)
    identity = np.eye(2, dtype=int)
    left = half * (identity + step)
    right = half * (step - identity)
    code = basis[:prime]
    flags = set()
    for relative in basis:
        alice_shift = left @ relative
        bob_shift = right @ relative
        # The first position coordinate is invariant under translation in V.
        flag = (alice_shift[0] % prime, bob_shift[0] % prime)
        assert flag not in flags
        flags.add(flag)
        alice = (code + alice_shift) % prime @ np.array([prime, 1])
        bob = (code + bob_shift) % prime @ np.array([prime, 1])
        recovered = matrix[np.ix_(alice * dimension + bob, alice * dimension + bob)]
        np.testing.assert_allclose(recovered, helper.T / dimension, atol=2e-12)
    assert len(flags) == dimension


def main():
    step = np.array([[0, 1], [0, 0]])
    for prime in (3, 5):
        dimension = prime**2
        code = np.eye(dimension)[:, :prime]
        rng = np.random.default_rng(67)
        random = rng.normal(size=(prime, prime)) + 1j * rng.normal(size=(prime, prime))
        mixed = random @ random.conj().T
        mixed /= np.trace(mixed)
        vector = np.r_[np.sqrt(3), 1, np.zeros(prime - 2)] / 2
        tests = [mixed, np.outer(vector, vector), np.ones((prime, prime)) / prime]
        for helper in tests:
            effect = code @ helper @ code.T
            result = conditional_state(prime, step, effect)
            check_coset_readout(prime, step, result, helper)
            eigenvalues = np.linalg.eigvalsh(partial_transpose(result, dimension))
            expected = np.abs(helper).sum()
            np.testing.assert_allclose(np.abs(eigenvalues).sum(), expected, atol=2e-12)
            print(f"p={prime}: transverse-support trace norm {expected:.12f}")
        fixed = np.eye(dimension)[:, np.arange(prime) * prime] @ np.ones(prime) / np.sqrt(prime)
        result = conditional_state(prime, step, np.outer(fixed, fixed))
        assert np.linalg.eigvalsh(partial_transpose(result, dimension))[0] > -2e-12


if __name__ == "__main__":
    main()
