# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact full-matrix checks for rank-one-matched two-copy PPT extensions."""
from fractions import Fraction as F
from itertools import combinations, product
from random import Random


def zero_matrix(size):
    return [[F(0) for _ in range(size)] for _ in range(size)]


def positive(matrix):
    """Decide positive semidefiniteness by rational Schur complements."""
    if not matrix:
        return True
    for i, row in enumerate(matrix):
        assert all(matrix[j][i] == val for j, val in enumerate(row))
        if row[i] < 0:
            return False
    pivot = max(range(len(matrix)), key=lambda i: matrix[i][i])
    coefficient = matrix[pivot][pivot]
    if coefficient == 0:
        return all(value == 0 for row in matrix for value in row)
    indices = [i for i in range(len(matrix)) if i != pivot]
    return positive(
        [[matrix[i][j] - matrix[i][pivot]*matrix[pivot][j]/coefficient
          for j in indices] for i in indices]
    )


def join(left, right):
    return (min(left, right), max(left, right))


def extension(weights, repeated, distinct):
    dimension = len(weights)
    states = list(product(range(dimension), repeat=3))
    index = {state: idx for idx, state in enumerate(states)}
    extended = zero_matrix(len(states))
    for l, weight in enumerate(weights):
        selected = [
            index[i, j, k] for i, j, k in states
            if (i == j and k == l) or (i == k and j == l)
        ]
        for x, y in product(selected, repeat=2):
            extended[x][y] = weight
    for i, j, k in states:
        row = index[i, j, k]
        if len({i, j, k}) == 3:
            population, coherence = distinct[i, *join(j, k)]
            extended[row][row] = population
            extended[row][index[i, k, j]] = coherence
        if j == k != i:
            extended[row][row] = repeated[i, j]
    assert all(extended[index[i, j, k]][index[p, q, r]]
               == extended[index[i, k, j]][index[p, r, q]]
               for (i, j, k), (p, q, r) in product(states, repeat=2))
    return extended


def partial_transpose(extended, dimension, axis):
    states = list(product(range(dimension), repeat=3))
    index = {state: idx for idx, state in enumerate(states)}
    result = zero_matrix(len(states))
    for x, y in product(states, repeat=2):
        left, right = list(x), list(y)
        left[axis], right[axis] = right[axis], left[axis]
        result[index[x]][index[y]] = extended[index[tuple(left)]][index[tuple(right)]]
    return result


def marginal(extended, dimension):
    return [
        [sum(extended[i*dimension+k][j*dimension+k] for k in range(dimension))
         for j in range(dimension**2)] for i in range(dimension**2)
    ]


def compact_a(weights, repeated, distinct):
    dimension = len(weights)
    labels = range(dimension)
    if any(repeated[i, j] < weights[j]**2/weights[i]
           for i, j in product(labels, repeat=2) if i != j):
        return False
    for triple in combinations(labels, 3):
        block = zero_matrix(3)
        for loc, i in enumerate(triple):
            buddies = tuple(j for j in triple if j != i)
            pop, coh = distinct[i, *buddies]
            if pop < coh:
                return False
            for other_loc, j in enumerate(triple):
                if i == j:
                    block[loc][loc] = (pop+coh)/2
                else:
                    k, = set(triple) - {i, j}
                    block[loc][other_loc] = weights[k]
        if not positive(block):
            return False
    return True


def compact_b(weights, repeated, distinct):
    dimension = len(weights)
    labels = range(dimension)
    for i, j, k in product(labels, repeat=3):
        if len({i, j, k}) == 3:
            lhs = distinct[i, *join(j, k)][0]*distinct[j, *join(i, k)][0]
            if lhs < weights[k]**2:
                return False
    for i in labels:
        buddies = [j for j in labels if j != i]
        block = [
            [(repeated[i, j] if j == k else distinct[i, *join(j, k)][1])
             - weights[j]*weights[k]/weights[i] for k in buddies]
            for j in buddies
        ]
        if not positive(block):
            return False
    return True


def check_exact(weights, repeated, distinct):
    dimension = len(weights)
    extended = extension(weights, repeated, distinct)
    assert positive(extended) == (
        all(value >= 0 for value in repeated.values())
        and all(pop >= abs(coh) for pop, coh in distinct.values())
    )
    for axis, compact in ((0, compact_a), (1, compact_b), (2, compact_b)):
        assert positive(partial_transpose(extended, dimension, axis)) == (
            compact(weights, repeated, distinct)
        )
    return marginal(extended, dimension)


def check_example(weights, repeated, distinct, expected, cycle, bose):
    extended = extension(weights, repeated, distinct)
    assert positive(extended)
    assert all(positive(partial_transpose(extended, 3, axis)) for axis in range(3))
    if bose:
        states = list(product(range(3), repeat=3))
        index = {state: idx for idx, state in enumerate(states)}
        assert all(extended[index[i, j, k]] == extended[index[i, k, j]]
                   for i, j, k in states)
    reduced = check_exact(weights, repeated, distinct)
    assert all(reduced[i*4][j*4] == 1 for i, j in product(range(3), repeat=2))
    assert all(not reduced[i][j] for i, j in product(range(9), repeat=2)
               if i != j and (i%4 != 0 or j%4 != 0))
    actual = {(i,j): reduced[3*i+j][3*i+j] for i, j in product(range(3), repeat=2)
              if i != j}
    assert actual == expected, actual
    assert actual[0,1]*actual[1,2]*actual[2,0] == cycle < 1
    trace = sum(reduced[i][i] for i in range(9))
    print(f'Bose support required={bose}, trace={trace}, directed cycle product={cycle}')


def examples():
    """Two inequivalent rational full-PPT examples with a three-cycle violation."""
    weights = F(1, 10), F(1, 10), F(4, 5)
    h = F(16, 25), F(6, 5), F(3, 160)
    forward_slack = F(1, 50), F(4, 25), F(1, 400)
    reverse_slack = F(32, 25), F(1), F(1, 64)
    repeated = {(i, j): weights[j]**2/weights[i] + (
        forward_slack[i] if (j-i) % 3 == 1 else reverse_slack[i])
        for i, j in product(range(3), repeat=2) if i != j}
    distinct = {(i, *[j for j in range(3) if j != i]): (h[i], h[i])
                for i in range(3)}
    expected = {(0, 1): F(43, 50), (1, 2): F(214, 25), (2, 0): F(107, 800),
                (0, 2): F(228, 25), (1, 0): F(12, 5), (2, 1): F(47, 320)}
    check_example(weights, repeated, distinct, expected, F(492307, 500000), True)

    weights = F(9, 10), F(1, 20), F(1, 20)
    p, r = (F(5), F(1, 2), F(5)), (F(1), F(1, 2), F(1))
    repeated = {(i, j): weights[j]**2/weights[i]*(F(3, 2) if i == 1 else 1)
                for i, j in product(range(3), repeat=2) if i != j}
    distinct = {}
    initial = {}
    initial_repeated = repeated.copy()
    for i in range(3):
        j, k = [j for j in range(3) if j != i]
        scale = weights[j]*weights[k]/weights[i]
        pop, coh = p[i]*scale, r[i]*scale
        initial[i,j,k] = (pop, coh)
        distinct[i,j,k] = ((pop+coh)/2, (pop+coh)/2)
        repeated[i,j] += (pop-coh)/2
        repeated[i,k] += (pop-coh)/2
    expected = {(0, 1): F(1,15), (1, 2): F(23,40), (2, 0): F(108,5),
                (0, 2): F(1,15), (1, 0): F(513,20), (2, 1): F(23,5)}
    check_example(weights, initial_repeated, initial, expected, F(207, 250), False)
    check_example(weights, repeated, distinct, expected, F(207, 250), True)
    assert marginal(extension(weights, initial_repeated, initial), 3) == marginal(extension(weights, repeated, distinct), 3)


def reduction_samples():
    rng = Random(1701)
    checked = 0
    for dimension in (2, 3, 4):
        labels = range(dimension)
        for _ in range(10):
            weights = [F(rng.randint(1, 4), 10) for i in labels]
            weights = [w/sum(weights) for w in weights]
            repeated = {(i, j): weights[j]**2/weights[i]*F(rng.randint(1, 8), 4)
                        for i, j in product(labels, repeat=2) if i != j}
            distinct = {}
            for i in labels:
                for j, k in combinations((loc for loc in labels if loc != i), 2):
                    scale = weights[j]*weights[k]/weights[i]
                    pop, coh = rng.randint(2, 8), rng.randint(-2, 2)
                    distinct[i,j,k] = (scale*F(pop, 4), scale*F(coh, 4))
            check_exact(weights, repeated, distinct)
            checked += 1
    print(f'Compact PPT conditions matched {checked} exact full-matrix cases')


if __name__ == '__main__':
    examples()
    reduction_samples()
