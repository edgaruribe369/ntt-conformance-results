#!/usr/bin/env python3
"""Verify the uniform-calendar fragmentation bound by all contiguous cuts."""
# SPDX-License-Identifier: MIT
from itertools import combinations, product
from fractions import Fraction


def optimum(sizes, m):
    n = len(sizes)
    if m >= n:
        return max(sizes)
    result = sum(sizes)
    for cuts in combinations(range(1,n),m-1):
        endpoints = (0,*cuts,n)
        result = min(result,max(sum(sizes[a:b]) for a,b in zip(endpoints,endpoints[1:])))
    return result


def upper(sizes,m):
    total = sum(sizes)
    largest = max(sizes)
    if m%2:
        return max(largest,total//((m+1)//2))
    return max(largest,(total+largest)//(m//2+1))


def ratio(m):
    return Fraction(2*m,m+1) if m%2 else Fraction(2*(m+1),m+2)


def main():
    count = 0
    for n in range(1,7):
        for sizes in product(range(1,6),repeat=n):
            for m in range(1,n+1):
                exact = optimum(sizes,m)
                assert exact <= upper(sizes,m)
                lower = max(Fraction(sum(sizes),m),max(sizes))
                assert Fraction(exact,lower) <= ratio(m)
                count += 1
    for m in range(1,13):
        sizes = tuple(1 if m%2 else m+2*(i%2) for i in range(m+1))
        exact = optimum(sizes,m)
        lower = max(Fraction(sum(sizes),m),max(sizes))
        assert Fraction(exact,lower) == ratio(m)
    print(f'{count:,} contiguous-cut comparisons and 12 sharpness constructions')


if __name__ == '__main__':
    main()
