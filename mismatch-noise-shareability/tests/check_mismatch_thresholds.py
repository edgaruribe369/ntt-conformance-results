# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact enumeration and direct partial traces for the paper's examples."""
from fractions import Fraction as F
from itertools import product
from math import comb, sqrt

import numpy as np
from scipy.optimize import linprog


def allocations(total, size):
    if size == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for rest in allocations(total - first, size - 1):
            yield (first, *rest)


def odds(probabilities, occupation):
    copies = 1 + sum(occupation)
    return copies * sum(p / (n + 1) for p, n in zip(probabilities, occupation)) - 1


def greedy(probabilities, copies):
    occupation = [0] * len(probabilities)
    for _ in range(copies - 1):
        index = max(range(len(probabilities)), key=lambda i:
                    probabilities[i] / ((occupation[i] + 1) * (occupation[i] + 2)))
        occupation[index] += 1
    return tuple(occupation)


def table(probabilities, occupation):
    return tuple(p * F(occupation[j], occupation[i] + 1)
                 for i, p in enumerate(probabilities)
                 for j in range(len(probabilities)) if i != j)


def feasible(probabilities, copies, odds_table):
    costs = np.array([table(probabilities, n)
                      for n in allocations(copies - 1, len(probabilities))], dtype=float).T
    count = costs.shape[1]
    result = linprog(np.zeros(count), A_ub=costs, b_ub=np.array(odds_table, dtype=float),
                     A_eq=np.ones((1, count)), b_eq=[1.0], method="highs")
    assert result.status in (0, 2), result.message
    return result.success


def marginal(signal, occupation, mass):
    dim = len(signal)
    copies = 1 + sum(occupation)
    state = np.zeros((dim,) * (copies + 1), dtype=complex)
    strings = list(product(range(dim), repeat=copies))
    for i, amplitude in enumerate(signal):
        histogram = list(occupation)
        histogram[i] += 1
        allowed = [string for string in strings
                   if all(string.count(label) == count for label, count in enumerate(histogram))]
        value = sqrt(mass * copies / ((occupation[i] + 1) * len(allowed))) * amplitude
        for string in allowed:
            state[(i, *string)] = value
    assert np.allclose(state, state.swapaxes(1, copies))
    flat = state.reshape(dim**2, -1)
    return flat @ flat.conj().T


def check_allocation():
    weights = [(1, 1), (2, 0, 3), (3, 2, 1), (9, 4, 1), (1, 1, 1),
               (0, 1, 0, 0), (6, 1, 3, 8), (1, 2, 3, 4, 5)]
    for vector in weights:
        probabilities = tuple(F(w, sum(vector)) for w in vector)
        for k in range(2, 14):
            expected = min(odds(probabilities, n) for n in allocations(k - 1, len(vector)))
            assert odds(probabilities, greedy(probabilities, k)) == expected
    print(f"{12 * len(weights)} exact greedy-versus-enumeration instances")


def check_horodecki():
    p = (F(1, 3),) * 3
    for k in range(2, 61):
        a, b = divmod(k + 2, 3)
        expected = (1 - F(1, a),
                    1 - (F(1, a) + F(2, a + 1))/3,
                    1 - F(1, a + 1))[b]
        costs = [sum(F(n[(i + 1) % 3], n[i] + 1) for i in range(3))/3
                 for n in allocations(k - 1, 3)]
        assert min(costs) == expected
        assert len(costs) == comb(k + 1, 2)

    boundary_table = tuple(F(4, 6) if (j - i) % 3 == 1 else F(1, 6)
                           for i in range(3) for j in range(3) if i != j)
    assert feasible(p, 4, boundary_table)
    assert not feasible(p, 5, boundary_table)
    print("59 exact Horodecki cyclic minima and the alpha=4 LP boundary")


def check_directional():
    p = (F(1, 2), F(1, 3), F(1, 6))
    n = greedy(p, 3)
    assert n == (1, 1, 0)
    assert odds(p, n) == F(3, 4)
    assert odds(p, greedy(p, 4)) == 1
    signal = np.sqrt(np.array(p, dtype=float)) * np.exp(1j * np.array([0.0, 0.2, -0.7]))
    mass = F(4, 7)
    d = np.zeros((3, 3))
    unequal = ~np.eye(3, dtype=bool)
    d[unequal] = float(mass) * np.array(table(p, n), dtype=float)
    expected = np.diag(d.ravel()).astype(complex)
    matched = np.arange(3)*4
    expected[np.ix_(matched, matched)] = float(mass) * np.outer(signal, signal.conj())
    assert np.allclose(marginal(signal, n, mass), expected)
    assert np.isclose(np.trace(expected), 1.0)
    assert feasible(p, 3, d[unequal] / float(mass))
    assert not feasible(p, 4, d[unequal] / float(mass))
    assert not feasible(p, 2, d.T[unequal] / float(mass))
    assert np.linalg.eigvalsh(expected.reshape(3, 3, 3, 3)
                             .transpose(0, 3, 2, 1).reshape(9, 9))[0] < 0
    print("Direct pure extension, three LP decisions, and partial-transpose check")


if __name__ == "__main__":
    check_allocation()
    check_horodecki()
    check_directional()
