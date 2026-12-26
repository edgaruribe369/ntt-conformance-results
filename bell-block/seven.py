# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact seven-qubit checks for the state construction of Lewis, arXiv:2611.05757.

Run with Python 3.10+ and no dependencies. All polynomials have coefficients
in ascending degree. P_k sums purities over subsets, without averaging.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import comb


def state():
    """Map bit strings to (sign, exponent of sqrt(x)), omitting zero entries."""
    edges = {2**i + 2**j for i, j in [(1, 3), (3, 2), (2, 4), (4, 5), (5, 1)]}
    psi = {63: (1, 1), 64: (1, 1)}
    for i, j in combinations(range(6), 2):
        k = 2**i + 2**j
        sign = -1 if k in edges else 1
        psi[k], psi[127 - k] = (sign, 0), (-sign, 0)
    return psi


def add_square(total, coeff):
    """Accumulate the square of a*u + b*sqrt(u*x) + c*x."""
    a, b, c = coeff
    for i, v in enumerate((a*a, 2*a*b, b*b + 2*a*c, 2*b*c, c*c)):
        total[i] += v


def polynomial(total):
    """Check cancellation of irrational terms and substitute u=(1-2x)/30."""
    a, b, c, d, e = total
    assert b == d == 0
    return (Q(a, 900), Q(c, 30) - Q(a, 225), Q(a, 225) - Q(c, 15) + e)


def enumerator(psi):
    """Sum |<psi|X^r Z^s|psi>|^2 by support size. Global phases cancel."""
    totals = [[0]*5 for _ in range(8)]
    for r in range(128):
        pairs = [(i, a*psi[i ^ r][0], t + psi[i ^ r][1])
                 for i, (a, t) in psi.items() if i ^ r in psi]
        for s in range(128):
            coeff = [0]*3
            for i, sign, j in pairs:
                coeff[j] += -sign if (i & s).bit_count() % 2 else sign
            add_square(totals[(r | s).bit_count()], coeff)
    return list(map(polynomial, totals))


def partial_trace(psi):
    """Directly compute each reduced density matrix and sum squared entries."""
    totals = [[0]*5 for _ in range(8)]
    for mask in range(128):
        rho = defaultdict(lambda: [0]*3)
        for i, (a, t) in psi.items():
            for j, (b, v) in psi.items():
                if (i ^ j) & ~mask == 0:
                    rho[i & mask, j & mask][t + v] += a*b
        for entry in rho.values():
            add_square(totals[mask.bit_count()], entry)
    return list(map(polynomial, totals))


def survival(weights, f):
    return sum(a * f**(7-j) * ((1-f)/3)**j for j, a in enumerate(weights))


def main():
    psi = state()
    weights = enumerator(psi)
    purities = partial_trace(psi)
    for k in range(8):
        predicted = tuple(sum(comb(7-j, k-j)*weights[j][i] for j in range(k+1))
                          / 2**k for i in range(3))
        assert purities[k] == predicted == purities[7-k]
    assert purities[0] == (1, 0, 0)
    assert purities[1] == (Q(7, 2), 0, 0)
    assert purities[2] == (Q(21, 4) + Q(11, 60), -Q(224, 60), Q(1664, 60))
    assert purities[3] == (Q(149, 30), -Q(148, 15), Q(1048, 15))
    for k, p in enumerate(purities[:4]):
        print(f'P{k} = {p[0]} + ({p[1]})x + ({p[2]})x^2')
    # Clear the square of the linear denominator. The two identities have
    # degree at most three in h, so four distinct rational points suffice.
    for h in map(Q, (1,2,3,4)):
        a,b,c = [u+h*v for u,v in zip(purities[3],purities[2])]
        a -= Q(38,8)+h*Q(21,4)
        z = (14*h+37)/(4*(52*h+131))
        assert b+2*c*z == 0
        assert a+b*z+c*z*z == 3*(4*h*h+h-23)/(4*(52*h+131))
    f = Q(1, 2)
    graph = survival([1, 0, 0, 3, 29, 42, 34, 19], f)
    a, b, c = (survival(column, f) for column in zip(*weights))
    assert c > 0
    x = -b/(2*c)
    value = a + b*x + c*x*x
    print(f'f={f}, x={x}, survival={value}, graph={graph}, gap={graph-value}')
    assert x == Q(17, 244)
    assert graph == Q(29, 2187)
    assert graph - value == Q(1, 14823)
    assert value < Q(33,2500) < graph
    assert 1-value*Q(3,2)**7 == Q(189,244)


if __name__ == '__main__':
    main()
