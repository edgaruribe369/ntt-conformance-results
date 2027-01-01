# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact rational tests of the finite rank/mark generating functions."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod


def phi(q, n):
    return prod(1-Fraction(1, q**i) for i in range(1, n+1))


def ratio(q, z, n):
    return prod((1+z*Fraction(1,q**i))/(1+Fraction(1,q**i)) for i in range(1,n+1))


def iso(q, n, d):
    return Fraction(prod(q**(2*(n-i))-1 for i in range(d)),
                    prod(q**(d-i)-1 for i in range(d)))


def kernel(q, a, b, k):
    sp = q**(k*k)*prod(q**(2*i)-1 for i in range(1,k+1))
    return iso(q,a,a-k)*iso(q,b,b-k)*sp/prod(q**i+1 for i in range(1,a+b+1))


def character(q, z, r, j):
    return kernel(q,r,j,r)/ratio(q,z,r+j)


def coefficient(q, z, r, k):
    if r==0:
        return Fraction(1)
    offset = r-k
    numerator = Fraction((-1)**offset, q**(offset*(offset-1)//2))
    numerator *= (1+z*Fraction(1,q**(2*r)))*prod(1+z*Fraction(1,q**i)
                                                 for i in range(1,r+k))
    return numerator/(phi(q*q,k)*phi(q,offset))


def exact_chain(q,z,widths):
    mass = {widths[0]: Fraction(1)}
    for a,b in zip(widths,widths[1:]):
        updated = Counter()
        for j, value in mass.items():
            factors = value*ratio(q,z,a+b)/ratio(q,z,j+b)
            for k in range(min(j,b)+1):
                updated[k] += factors*kernel(q,j,b,k)
        mass = updated
    return mass


def spectral(q,z,widths):
    physical = prod(ratio(q,z,a+b) for a,b in zip(widths,widths[1:]))
    transformed = [prod(character(q,z,r,b) for b in widths) for r in range(min(widths)+1)]
    return {k: physical*sum(coefficient(q,z,r,k)*transformed[r]
                            for r in range(k,len(transformed))) for k in range(len(transformed))}


if __name__ == '__main__':
    for q,z,widths in product((2,3,5),
                              (Fraction(0),Fraction(-1,2),Fraction(1,2),Fraction(1),Fraction(3,2)),
                              product(range(6),repeat=3)):
        assert exact_chain(q,z,widths)==spectral(q,z,widths), (q,z,widths)
    print("PASS rational finite marked PGFs at 3,240 chains and arguments")
