# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact subsystem-trace check of a seven-qubit wheel perturbation.

Use integer coefficients and Gaussian integers as pairs of Python ints.
The unnormalized vector is scaled by sqrt(128) to eliminate all radicals.
"""
from itertools import combinations
from math import comb
from fractions import Fraction as Q

GRAPH = (98,69,74,84,104,81,63)
TERMS = (
    {0:1},
    {43:2,126:2,58:1,111:-1,168:-1,224:1},
    {72:1,199:1,85:3,131:-2,203:2,143:-1,146:1,214:2,218:1,158:2,29:-8},
    {39:-9,114:7,181:-1,54:14,253:-5},
    {199:-8},
)
EXPECTED = [
    {10:1296,12:16324,14:50176},
    {8:6048,10:6112,12:452060,14:62976},
    {6:-512,8:13600,10:55952,12:18256,14:364032},
]


def amplitudes(x):
    """Construct the computational amplitude from the signed graph expansion."""
    edges = sum((x >> j & 1) * (x & mask).bit_count()
                for j,mask in enumerate(GRAPH))
    assert edges % 2 == 0
    sign = (-1)**(edges//2)
    out = []
    for row in TERMS:
        value = [0,0]
        for j,c in row.items():
            value[j >> 7] += sign*c*(-1)**(x & j).bit_count()
        out.append(value)
    return out


def purity(state,mask):
    """Return the scaled purity polynomial by summing squared matrix entries."""
    keep = [i for i in range(128) if i & mask == i]
    drop = [i for i in range(128) if i & mask == 0]
    poly = [0]*17
    for r in keep:
        for s in keep:
            real,imag = [0]*9,[0]*9
            for k in drop:
                for j,(a,b) in enumerate(state[r|k]):
                    for l,(c,d) in enumerate(state[s|k]):
                        real[j+l] += a*c + b*d
                        imag[j+l] += b*c - a*d
            for j in range(9):
                for l in range(9):
                    poly[j+l] += real[j]*real[l] + imag[j]*imag[l]
    return poly


def check():
    state = [amplitudes(x) for x in range(128)]
    sectors = []
    for k in range(4):
        value = [0]*17
        for cut in combinations(range(7), k):
            p = purity(state,sum(1 << i for i in cut))
            for j,c in enumerate(p):
                value[j] += 2**k*c
        for l,prev in enumerate(sectors):
            for j,c in enumerate(prev):
                value[j] -= comb(7-l,k-l)*c
        assert all(a % 128**2 == 0 for a in value)
        sectors.append(value)
    sectors = [[a//128**2 for a in row] for row in sectors]
    n = sectors[0]
    print('N',n)
    for k in (1,2,3):
        coeff = {j: v-(3*n[j] if k == 3 else 0)
                 for j,v in enumerate(sectors[k])}
        actual = {j:v for j,v in coeff.items() if v}
        print(k,actual)
        assert actual == EXPECTED[k-1]
    # Put t^2=1/(128h), h>=1. The normalized sector weights are
    # 15+12h+4(h^2+h-1) <= 31h^2, 5+2h <= 7h, and 1, respectively.
    # Each positive term after division by t^6 is largest at h=1
    # under these bounds, by the checked exponents.
    total = Q(-512)
    for row, factor, degree in zip(EXPECTED, (31,7,1), (2,1,0)):
        for j,v in row.items():
            if j == 6:
                assert v == -512
                continue
            assert v>0 and j % 2 == 0 and j//2-3 >= degree
            total += factor*v*Q(1,128)**(j//2-3)
    assert total + 512 == Q(117242915,262144) < 448


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check()
