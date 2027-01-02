# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Independent full-Hilbert and occupation-cone SDP checks via eigenvector cuts.

The optimization has no SDP solver dependency. Each LP relaxes positivity to
finitely many rank-one inequalities. A diagonally shifted witness supplies the
opposite endpoint of the bracket.
"""
from collections import defaultdict
from itertools import combinations, product

import numpy as np
from scipy.optimize import linprog


def entries(dimension):
    return tuple(combinations(range(dimension), 2))


def full_extension_blocks(dimension, copies):
    """Build sum_j W_(AB_j), directly in the computational basis."""
    pairs = {pair: position + dimension**2
             for position, pair in enumerate(entries(dimension))}
    variable_count = dimension**2 + 2*len(pairs)
    charges = defaultdict(list)
    for basis in product(range(dimension), repeat=copies + 1):
        alice, *receivers = basis
        charge = [receivers.count(label) for label in range(dimension)]
        charge[alice] -= 1
        charges[tuple(charge)].append(basis)

    for group in charges.values():
        positions = {basis: index for index, basis in enumerate(group)}
        block = np.zeros((len(group), len(group), variable_count), dtype=complex)
        for index, basis in enumerate(group):
            for receiver in range(1, copies + 1):
                alice, bob = basis[0], basis[receiver]
                variable = alice * dimension + bob
                block[index, index, variable] += 1
                if alice != bob:
                    continue
                for other in range(dimension):
                    if other == alice:
                        continue
                    target = list(basis)
                    target[0] = target[receiver] = other
                    col = positions[tuple(target)]
                    pair = tuple(sorted((alice, other)))
                    block[index, col, pairs[pair]] += 1
                    block[index, col, pairs[pair]+len(pairs)] += 1j if alice < other else -1j
        yield block


def occupation_blocks(dimension, copies):
    """Build dual blocks for the occupation-matrix primal criterion."""
    pairs = entries(dimension)
    variable_count = dimension**2 + 2*len(pairs)
    occupations = {tuple(labels.count(i) for i in range(dimension))
                   for labels in product(range(dimension), repeat=copies - 1)}
    for occupation in sorted(occupations):
        block = np.zeros((dimension, dimension, variable_count), dtype=complex)
        for i in range(dimension):
            block[i, i, i * dimension + i] = 1
            for j in range(dimension):
                if j != i:
                    block[i, i, i * dimension + j] = occupation[j] / (occupation[i] + 1)
        for index, (i, j) in enumerate(pairs):
            block[i, j, dimension**2 + index] = 1
            block[j, i, dimension**2 + index] = 1
            block[i, j, dimension**2 + len(pairs) + index] = 1j
            block[j, i, dimension**2 + len(pairs) + index] = -1j
        yield block


def threshold(signal, copies, blocks, upper_diagonal_shift, precision=3e-7):
    """Bound p for p*signal + (1-p)*I/d^2 using cone separation."""
    dimension = int(np.sqrt(len(signal)))
    pair_count = len(entries(dimension))
    diag_count = dimension**2
    normalized_identity = np.r_[np.full(diag_count, 1/diag_count), np.zeros(2*pair_count)]
    objective = np.r_[np.diag(signal).real - np.full(diag_count, 1/diag_count),
                      [2*signal[i*dimension+i, j*dimension+j].real
                       for i, j in entries(dimension)],
                      [2*signal[i*dimension+i, j*dimension+j].imag
                       for i, j in entries(dimension)]]
    constraints = []
    bounds = [(0, diag_count)] * diag_count + [(-copies*diag_count, copies*diag_count)] * (2*pair_count)
    for iteration in range(400):
        result = linprog(objective, A_eq=[normalized_identity], b_eq=[1],
                         A_ub=constraints or None,
                         b_ub=np.zeros(len(constraints)) if constraints else None,
                         bounds=bounds, method='highs',
                         options={'primal_feasibility_tolerance': 1e-9,
                                  'dual_feasibility_tolerance': 1e-9})
        if not result.success:
            raise RuntimeError(result.message)
        minimum_eigenvalue = 0.0
        for block in blocks:
            spectrum, basis = np.linalg.eigh(block @ result.x)
            minimum_eigenvalue = min(minimum_eigenvalue, spectrum[0])
            for index in np.flatnonzero(spectrum < -5e-10):
                eigenvector = basis[:, index]
                gradient = np.einsum('i,j,ijv->v', eigenvector.conj(), eigenvector, block).real
                constraints.append(-gradient)
        if result.fun < 0:
            lower = min(1.0, -1/result.fun)
            shift = (-minimum_eigenvalue + 1e-12)/upper_diagonal_shift
            upper = min(1.0, -(1 + shift)/result.fun)
            if upper - lower < precision:
                return lower, upper, iteration + 1
    raise RuntimeError('failed to bracket extension threshold')


def maximally_correlated(matrix):
    dimension = len(matrix)
    labels = np.arange(dimension)*(dimension+1)
    state = np.zeros((dimension**2, dimension**2), dtype=matrix.dtype)
    state[np.ix_(labels, labels)] = matrix
    return state


def two_qubit_spectral_residual(signal, p):
    state = p*signal + (1-p)*np.eye(4)/4
    bob = np.einsum('abad->bd', state.reshape(2, 2, 2, 2))
    return np.trace(bob @ bob)-np.trace(state @ state)+4*np.sqrt(np.linalg.det(state))


def compare(matrix, copies, expected=None):
    from scipy.optimize import brentq

    dimension = len(matrix)
    signal = maximally_correlated(matrix)
    full = threshold(signal, copies, list(full_extension_blocks(dimension, copies)), copies)
    compressed = threshold(signal, copies, list(occupation_blocks(dimension, copies)), 1)
    assert max(full[0], compressed[0])-min(full[1], compressed[1]) < 2e-8
    if dimension == copies == 2:
        expected = brentq(lambda p: two_qubit_spectral_residual(signal, p), 0, 1-1e-12)
    if expected is not None:
        assert full[0]-2e-8 <= expected <= full[1]+2e-8
        assert compressed[0]-2e-8 <= expected <= compressed[1]+2e-8
    print(f'd={dimension}, k={copies}, full={full}, occupations={compressed}, exact={expected}', flush=True)


def run():
    for dimension, rank in ((2,2), (3,2), (3,3), (4,2), (4,3)):
        weights = np.r_[np.full(rank, 1/np.sqrt(rank)), np.zeros(dimension-rank)]
        for copies in (2,3):
            expected = rank*(copies+dimension)/(dimension**2*(copies-1)+rank*(copies+dimension))
            compare(np.outer(weights, weights), copies, expected)

    for p in (.7, .9):
        vector = np.sqrt([p, 1-p])
        for copies in (2,3,4):
            compare(np.outer(vector, vector), copies)
    for probabilities in ([.6,.3,.1], [.7,.2,.1]):
        vector = np.sqrt(probabilities)
        for copies in (2, 3):
            compare(np.outer(vector, vector), copies)

    # Vary the cyclic coherence phase while keeping all magnitudes fixed.
    for phase in (1, 1j, -1):
        compare(np.array([[.4,.13,.09*phase],[.13,.3,.11],[.09*np.conj(phase),.11,.3]]), 3)


if __name__ == '__main__':
    run()
