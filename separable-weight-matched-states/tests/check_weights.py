# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact local fixtures for rank-one matched separable and PPT weights."""
from fractions import Fraction as F
from itertools import permutations, product
from math import isqrt, prod


def cycles(dimension):
    for length in range(2, dimension + 1):
        for labels in permutations(range(dimension), length):
            if labels[0] == min(labels):
                yield labels


def ratios(data, labels):
    return prod(data[i, j] for i, j in zip(labels, labels[1:] + labels[:1]))


def cycle_threshold(data, dimension, max_length=None):
    """Return the exact pair (weighted product, cycle length) for the minimum."""
    value, length = F(1), 1
    for cycle in cycles(dimension):
        if max_length is not None and len(cycle) > max_length:
            continue
        product_value = ratios(data, cycle)
        if product_value**length < value**len(cycle):
            value, length = product_value, len(cycle)
    return value, length


def identity(size):
    return [[F(i == j) for j in range(size)] for i in range(size)]


def positive(matrix):
    """Exact PSD check using Schur complements, including zero pivots."""
    matrix = [row[:] for row in matrix]
    assert matrix == list(map(list, zip(*matrix)))
    while matrix:
        pivot = matrix[0][0]
        if pivot < 0 or (pivot == 0 and any(matrix[0][1:])):
            return False
        if pivot == 0:
            matrix = [row[1:] for row in matrix[1:]]
        else:
            matrix = [[matrix[i][j] - matrix[i][0]*matrix[0][j]/pivot
                       for j in range(1, len(matrix))]
                      for i in range(1, len(matrix))]
    return True


def subtract(left, right):
    return [[a - b for a, b in zip(lrow, rrow)]
            for lrow, rrow in zip(left, right)]


def pair_trace(left, right):
    return sum(left[i][j]*right[j][i] for i, j in product(range(len(left)), repeat=2))


def partial_transpose(matrix, dimension):
    edges = tuple(product(range(dimension), repeat=2))
    return [[matrix[dimension*i + l][dimension*k + j] for k, l in edges]
            for i, j in edges]


def grouped_tensor(tensor_left, tensor_right):
    """Tensor two equal-local-size bipartite matrices, grouping Alice labels."""
    dim1 = isqrt(len(tensor_left))
    dim2 = isqrt(len(tensor_right))
    labels = tuple(product(range(dim1), range(dim2), range(dim1), range(dim2)))
    return [[tensor_left[i*dim1+j][u*dim1+w] * tensor_right[a*dim2+b][v*dim2+x]
             for u, v, w, x in labels] for i, a, j, b in labels]


def diagonal_twirl(matrix, dimension):
    labels = tuple(product(range(dimension), repeat=2))
    return [[value if i == j or (labels[i][0] == labels[i][1] and
                                  labels[j][0] == labels[j][1]) else F(0)
             for j, value in enumerate(row)] for i, row in enumerate(matrix)]


def check_qutrit():
    """Verify the exact cycle for the published full-PPT rational example."""
    table = {(0, 1): F(1, 15), (1, 2): F(23, 40), (2, 0): F(108, 5),
             (0, 2): F(1, 15), (1, 0): F(513, 20), (2, 1): F(23, 5)}
    assert 3 + sum(table.values()) == F(6667, 120)
    assert cycle_threshold(table, 3) == (F(207, 250), 3)
    assert cycle_threshold(table, 3, max_length=2) == (1, 1)
    assert F(938, 1000)**3 < F(207, 250) < F(940, 1000)**3
    print("Qutrit: PPT fraction 1 and matched scaling (207/250)^(1/3).")


def exact_cycle_family(dimension, scale):
    return {(i, j): (scale if (j-i) % dimension == 1 else 1/scale)
            for i, j in product(range(dimension), repeat=2) if i != j}


def check_ququart():
    """A four-cycle is the sole smallest cycle; all pair tests already pass."""
    table = exact_cycle_family(4, F(1, 2))
    assert 4 + sum(table.values()) == 22
    assert cycle_threshold(table, 4) == (F(1, 16), 4)
    assert cycle_threshold(table, 4, max_length=2) == (1, 1)
    assert 1 - F(4, 22)*(1 - F(1, 2)) == F(10, 11)
    print("Ququart: separable fraction 10/11, PPT fraction 1, critical 4-cycle.")


def check_synchronization():
    """Distinct critical cycle lengths 3 and 4 need a joint cycle of length 12."""
    left = exact_cycle_family(3, F(1, 3))
    right = exact_cycle_family(4, F(1, 2))
    left.update({(i, i): F(1) for i in range(3)})
    right.update({(i, i): F(1) for i in range(4)})
    vertices = tuple(product(range(3), range(4)))
    assert all(left[i, j]*right[a, b] >= F(1, 6)
               for (i, a), (j, b) in product(vertices, repeat=2))
    orbit = tuple((i % 3, i % 4) for i in range(12))
    assert len(set(orbit)) == len(vertices)
    assert prod(left[i, j]*right[a, b] for (i, a), (j, b)
                in zip(orbit, orbit[1:] + orbit[:1])) == F(1, 6)**12
    print("Composite-twirled critical cycle synchronizes 3 and 4 in length 12.")


def check_qubit_tensor():
    # Single-copy separable component is the exact phase average of the
    # product with squared Bob amplitudes (1,1/2) and Alice (2/13,4/13).
    rho = [[F(v, 13) for v in row] for row in
           ((4, 0, 0, 4), (0, 1, 0, 0), (0, 0, 4, 0), (4, 0, 0, 4))]
    sigma = [[F(v, 13) for v in row] for row in
             ((2, 0, 0, 2), (0, 1, 0, 0), (0, 0, 4, 0), (2, 0, 0, 2))]
    assert positive(subtract(rho, sigma))
    assert positive(partial_transpose(sigma, 2))
    trace_sigma = sum(sigma[i][i] for i in range(4))
    assert trace_sigma == F(9, 13)

    # Direct dual upper certificate, independent of the projection argument.
    v = (0, -2, 1, 0)
    q = [[F(a*b, 2) for b in v] for a in v]
    q_transpose = partial_transpose(q, 2)
    y = [[q_transpose[i][j] + (i == j) for j in range(4)] for i in range(4)]
    assert positive(y)
    assert positive(subtract(partial_transpose(y, 2), identity(4)))
    assert pair_trace(y, rho) == trace_sigma
    rho2, sigma2, y2 = grouped_tensor(rho, rho), grouped_tensor(sigma, sigma), grouped_tensor(y, y)
    assert positive(subtract(rho2, sigma2))
    assert positive(y2)
    assert positive(subtract(partial_transpose(y2, 4), identity(16)))
    assert sum(sigma2[i][i] for i in range(16)) == pair_trace(y2, rho2) == F(81, 169)

    # Composite dephasing retains all diagonal mismatches and the fully
    # matched block. At the resulting critical matched scaling 1/4, the
    # diagonal mismatches dominate the indicated single twirled product.
    twirled = diagonal_twirl(rho2, 4)
    p = F(16, 169)
    table = {(i, j): twirled[i*4+j][i*4+j]/p
             for i, j in product(range(4), repeat=2) if i != j}
    assert cycle_threshold(table, 4) == (F(1, 16), 2)
    assert cycle_threshold(table, 4, max_length=2) == (F(1, 16), 2)
    r = (F(1), F(1, 2), F(1, 2), F(1, 4))
    assert all(p*r[j]/(4*r[i]) <= twirled[i*4+j][i*4+j] for i, j in table)
    assert sum(twirled[i*4+j][i*4+j] for i, j in table) + p == F(121, 169)
    print("Two qubit copies: fraction 81/169 before twirl and 121/169 after.")


def check_horodecki():
    for alpha in map(F, (3, 4, 5)):
        matched_mass = F(2, 7)
        table = {(i,j): (alpha if (j-i)%3 == 1 else 5-alpha)/2
                 for i,j in product(range(3), repeat=2) if i != j}
        ratio, length = cycle_threshold(table, 3)
        scale = (5-alpha)/2
        assert ratio == scale**length
        assert 1-matched_mass*(1-scale) == (10-alpha)/7
        assert (5-alpha)/2 + (1-(5-alpha)/2)*F(5,7) == (10-alpha)/7
    print("Horodecki decomposition improved by moving the separable diagonal summand.")


def check_penalty():
    matched = (0,4,8)
    rho = [[F(0) for j in range(9)] for i in range(9)]
    projector = [[F(0) for j in range(9)] for i in range(9)]
    for i,j in product(matched, repeat=2):
        rho[i][j] = F(1,12)
        projector[i][j] = F(i==j)-F(1,3)
    for i,j in product(range(3), repeat=2):
        if i!=j:
            rho[3*i+j][3*i+j] = F(1,24) if {i,j}=={0,1} else F(1,6)
    assert sum(rho[i][i] for i in range(9)) == 1
    w = [[48*value for value in row] for row in projector]
    w[0][4] -= 12
    w[4][0] -= 12
    w[1][1] += 12
    w[3][3] += 12
    assert positive([[value+9*(i==j) for j,value in enumerate(row)] for i,row in enumerate(w)])
    assert pair_trace(w,rho) == -1
    assert pair_trace(projector,rho) == 0
    print("Exact finite witness certifies 1/9 on the nonattainment example.")


if __name__ == "__main__":
    check_qutrit()
    check_ququart()
    check_synchronization()
    check_qubit_tensor()
    check_horodecki()
    check_penalty()
