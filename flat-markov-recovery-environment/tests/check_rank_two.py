"""Independent check for the rectangular rank-two fidelity law."""
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
import math
import numpy as np


def chain_solution(e, t):
    difference = t - e
    diagonals = np.zeros(e)
    sum_roots = 0.0
    for residue in range(min(e, difference)):
        chain = list(range(residue, e, difference))
        count = len(chain)
        sum_roots += math.sqrt(count * (count + 1))
        for index, level in enumerate(chain):
            diagonals[level] = (count - index) / (count + 1)
    return diagonals, sum_roots ** 2 / (e * t)


def fidelity(first, second):
    eigs = np.linalg.eigvalsh(first @ first.conj().T + second @ second.conj().T)
    return np.sqrt(eigs[eigs > 1e-12]).sum() ** 2 / (first.shape[1] * first.shape[0])


def exact_rank(e, t, r):
    e, t = sorted((e, t))
    while True:
        if t > e * r:
            return False
        if t == e * r or 2 * t <= e * r:
            return True
        e, t = sorted((e, e * r - t))


rng = np.random.default_rng(20270101)
cases = 0
for e in range(1, 13):
    for t in range(e + 1, 3 * e + 4):
        diagonals, exact = chain_solution(e, t)
        assert np.all(diagonals[:-1] >= diagonals[1:])
        first = np.zeros((t, e))
        second = np.zeros((t, e))
        first[np.arange(e), np.arange(e)] = np.sqrt(diagonals)
        second[t - e + np.arange(e), np.arange(e)] = np.sqrt(1 - diagonals)
        assert np.allclose(first.T @ first + second.T @ second, np.eye(e))
        assert np.isclose(fidelity(first, second), exact)
        assert (abs(exact - 1) < 1e-9) == exact_rank(e, t, 2)
        for _ in range(10):
            raw = rng.standard_normal((2 * t, e)) + 1j * rng.standard_normal((2 * t, e))
            isometry, _ = np.linalg.qr(raw)
            assert fidelity(isometry[:t], isometry[t:]) <= exact + 1e-9
            cases += 1
assert np.isclose(chain_solution(3, 5)[1], (8 + 4 * math.sqrt(3)) / 15)
print(f'{cases} random rank-two channels bounded; all chain optimizers attained')
