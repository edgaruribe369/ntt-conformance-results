# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact Pauli packing witnesses and binary Gauss-sum diagnostics.

The phase table acts on m-bit strings in increasing binary order, truncated
to low bits for m < 3. A real Pauli is specified by a pair of binary masks.
"""
from itertools import combinations
from math import comb

P = (0, 1, 3, 6, 7, 4, 5, 2)


def rho(m):
    return 8*(m//4) + (1 << (m % 4))


def parity(u, v):
    return (u & v).bit_count() % 2


def four():
    # Seven generators with leading Z, plus one with leading XZ.
    return [(q, 8 | P[q]) for q in range(1, 8)] + [(8, 8)]


def skew(m):
    if m <= 3:
        return [(q, P[q] % (1 << m)) for q in range(1, 1 << m)]
    gen = four()
    ox = oz = 0
    for x, z in gen:
        ox ^= x
        oz ^= z
    assert parity(ox, oz) == 0
    return gen + [(ox | (x << 4), oz | (z << 4)) for x, z in skew(m-4)]


def check(m):
    labels = [(0, 0)] + skew(m)
    assert len(labels) == rho(m)
    assert all(0 <= x < 1 << m and 0 <= z < 1 << m for x,z in labels)
    assert all(parity(x^u,z^v) == 1 for (x,z),(u,v) in combinations(labels,2))
    # Extremal ranks require surjectivity, hence the stated Gauss sum.
    for length in (2*m, 2*m+1):
        value = sum(comb(length,j)*(-1)**(j*(j+1)//2) for j in range(length+1))
        if value == 1 << (length-m):
            assert length+1 <= rho(m)
    assert rho(m+1) <= 2*rho(m)
    assert (rho(m+1) == 2*rho(m)) == (m < 3)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    for n in range(65):
        check(n)
    print('Pauli constructions and Gauss-sum bounds checked for 0 to 64 residual qubits.')
