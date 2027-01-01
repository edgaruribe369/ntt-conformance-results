# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Certified six-decimal binary joint masses at exposure one."""
from fractions import Fraction as Q
from math import prod


def phi(q, n):
    return prod(1-Q(1, q**i) for i in range(1,n+1))


def exp_minus(integer):
    """Use positive exponential Taylor terms, then take reciprocal."""
    n = integer*4 + 90
    term = total = Q(1)
    for i in range(1, n+1):
        term *= Q(integer, i)
        total += term
    upper = total + term*Q(integer,n+1)/(1-Q(integer,n+2))
    return 1/upper, 1/total


def certified(k, h):
    """Exact fraction interval from first seven modes and product tail."""
    finite_pi = prod(1+Q(1,2**i) for i in range(1,72))
    pi_bounds = finite_pi, finite_pi/(1-Q(1,2**71))
    low = high = Q(0)
    for r in range(k,7):
        offset = r-k
        prefactor = Q((-1)**offset, 2**(offset*(offset-1)//2 + h))
        prefactor /= phi(4,k)*phi(2,offset)
        log_coeff = [Q(0)]
        for j in range(1,h+1):
            term = Q(1,2**((k+r)*j))/(1-Q(1,2**j)) - Q(1,2**(2*r*j))
            log_coeff.append(Q((-1)**j,j)*term)
        if h:
            log_coeff[1] += Q(1,2**r)
        coeff = [Q(1)]
        for j in range(1,h+1):
            coeff.append(sum(i*log_coeff[i]*coeff[j-i] for i in range(1,j+1))/j)
        lo, hi = exp_minus(2**r)
        aa = [prefactor*coeff[h]*x*y for x in pi_bounds for y in (lo,hi)]
        low += min(aa)
        high += max(aa)
    # Apply Cauchy at |z|=.5. Forced coefficient multiplies by 2^(-h),
    # canceling the Cauchy penalty. In all infinite products the lower
    # bound for absolute denominator is at least 1/4; Pi_∞<e<3.
    # Consequently each r>=7 contributes at most 192*2^{-(2^r-1)}.
    tail = Q(384,2**127)
    return low-tail, high+tail


if __name__ == '__main__':
    expected = ((289689,75226,10490),(315199,50150,4179),(59832,5734,281))
    for k in range(3):
        for h in range(3):
            lo, hi = certified(k,h)
            target = Q(expected[k][h],10**6)
            err = Q(1,2*10**6)
            assert target-err < lo < hi < target+err
    print("PASS 9 certified six-decimal binary joint norm/rank masses")
