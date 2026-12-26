"""Rigorous rational bounds for the ideal five-carrier measurement comparison."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from itertools import combinations
from math import comb, isqrt
from fractions import Fraction as F
import numpy as np
from erasure import perfect, single, unfold, w_value


def measure():
    """Recover both outcome laws from all 32 equiprobable survivor states."""
    a, b = single(5)
    u, v = perfect()
    identity = np.eye(2)
    p = np.zeros(3)
    q = np.zeros(3)
    for j in range(6):
        for keep in combinations(range(5), j):
            for one, two, data in [(a, b, p), (u, v, q)]:
                A, B = [unfold(z, keep)[0] for z in [one, two]]
                rho = (A+B)@(A+B).T/2
                effect = np.zeros_like(rho)
                if data is p and j:
                    x, y = single(j)
                    effect = np.outer(x, y)+np.outer(y, x)
                if data is q and j >= 3:
                    decoder = np.column_stack([A, B])*np.sqrt(2**(5-j))
                    effect = decoder@np.kron(identity[::-1], np.eye(2**(5-j)))@decoder.T
                first = np.trace(rho@effect)
                second = np.trace(rho@effect@effect)
                assert abs(first-((j/5)**.5 if data is p else float(j >= 3))) < 1.e-11
                data += np.array([(second-first)/2, 1-second, (second+first)/2])/32
    W = w_value(5, .5)
    assert max(abs(p-[(31/32-W)/2, 1/32, (31/32+W)/2])) < 1.e-11
    assert max(abs(q-[0., .5, .5])) < 1.e-11
    print("64 pattern measurements passed")


def tail(estimate, m):
    """Exact rational probability of a tie or reversal for the given W."""
    zero, minus = F(1, 32), (F(31, 32)-estimate)/2
    plus = 1-zero-minus
    den = 2*minus.denominator*zero.denominator
    coeff = [int(den*x/2) for x in (minus, minus+zero, zero+plus, plus)]
    assert sum(coeff) == den and min(coeff) >= 0
    a = [1]
    for _ in range(m):
        b = [0]*(len(a)+3)
        for i, k in enumerate(coeff):
            for j, x in enumerate(a):
                b[i+j] += k*x
        a = b
    assert sum(a) == den**m
    return F(sum(a[:2*m+1]), den**m)


if __name__ == "__main__":
    measure()
    scale = 10**12
    low = F(sum(comb(5,j)*isqrt((j*scale**2)//5) for j in range(6)), 32*scale)
    high = low + F(1, scale)
    assert all(tail(high, m) > F(1, 20) for m in range(1,71))
    assert tail(low, 71) < F(1, 20)
    print("First shot count below five percent: 71 per code")
    for m in [64, 70, 71, 80, 100]:
        lo, hi = tail(high, m), tail(low, m)
        assert lo <= hi
        print(f"{m} shots per code: tie or reversal in "
              f"({int(lo*10**8)/1e8:.8f}, {(int(hi*10**8)+1)/1e8:.8f})")
        if m == 80:
            assert F(3953067, 10**8) < lo <= hi < F(3953068, 10**8)
        if m == 100:
            assert hi < F(1, 20)
