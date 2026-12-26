# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Eight skew rotations give a Pauli measurement basis for all cutoffs."""
from fractions import Fraction as Q
from itertools import product

G = [98,69,74,84,104,81,63]
R = [3,12,17,36,68]
L = [18,30,2,9,0]
# Ordered left to right in the matrix product. (flip k, degree, multiplier)
TERMS = [(10,1,-1), (11,1,2), (15,1,1), (24,1,1), (27,1,-1),
         (31,1,2), (6,2,-8), (12,3,4)]


def sign(mask):
    return (-1)**mask.bit_count()


def linear(x, rows):
    result = 0
    for j,r in enumerate(rows):
        if x>>j&1:
            result ^= r
    return result


def build():
    """Represent a real vector as a polynomial in t."""
    v = [{0:1}]
    for k,d,a in reversed(TERMS):
        assert sign(k & linear(k,L)) == -1
        w = [row.copy() for row in v] + [{} for _ in range(d)]
        for j,row in enumerate(v):
            for x,c in row.items():
                s = w[j+d]
                s[x^k] = s.get(x^k,0)+a*c*sign(k & linear(x,L))
        v = w
    assert len({linear(i,R) for i in range(32)}) == 32
    def label(i):
        y = linear(i,R)
        return y + 128*((34&y).bit_count()%2)
    return [{label(i):a for i,a in row.items()} for row in v]


def sectors(rows):
    """Compute N times A_j, subtracting 3N at j=3 in the graph basis."""
    out = [[0]*(4*len(rows)-3) for _ in range(4)]
    for x,z in product(range(128),repeat=2):
        weight = (x|z).bit_count()
        if weight>3:
            continue
        k = z^linear(x,G)^128*((x&z).bit_count()%2)
        b = [0]*(2*len(rows)-1)
        for i,r in enumerate(rows):
            for j,c in r.items():
                factor = c*sign(x&j)*sign((j&k)>>7)
                for h,s in enumerate(rows):
                    b[i+h] += factor*s.get(j^k,0)
        for i,p in enumerate(b):
            for j,q in enumerate(b):
                out[weight][i+j] += p*q
    out[3] = [z-3*a for z,a in zip(out[3],out[0])]
    assert not any(any(row[1::2]) for row in out)
    return [row[::2] for row in out]


def main():
    N,A,B,C = sectors(build())
    assert not any(A)
    assert B[:5] == [0,0,0,0,4352]
    assert C[:5] == [0,0,0,-512,2816]
    for row in (N,A,B,C):
        print(*row)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
