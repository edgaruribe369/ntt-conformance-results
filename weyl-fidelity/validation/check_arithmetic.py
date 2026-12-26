"""Exact classical channels of cyclic matched-basis Bell measurements.

Run python3 -B check_arithmetic.py. Standard library only.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd, prod


def powers(d):
    """Return pairs (base prime, maximal power) for small test dimensions."""
    out = []
    for p in range(2, d + 1):
        if d % p == 0:
            power = 1
            while d % p == 0:
                d //= p
                power *= p
            out.append((p, power))
    return out


def lines(d):
    # Mark primitive generators already accounted for without assuming a
    # projective-line parametrization or a count of directions.
    seen = set()
    for a, b in product(range(d), repeat=2):
        if (a, b) not in seen and gcd(a, b, d) == 1:
            seen.update((i*a % d, i*b % d) for i in range(d))
            yield (a, b)


def local_moment(p, order):
    if order == 1:
        return Q(1)
    return (Q((p+1)*p, order) + Q(p**3, order**4)) / (p*p + p + 1)


def score(y, factors):
    value = Q(1)
    for p, power in factors:
        order = power // gcd(y, power)
        if order > 1:
            value *= Q(-p, order*order)
    return value


def check_dimension(d):
    factors = powers(d)
    p = factors[0][0]
    directions = list(lines(d))
    n = len(directions)
    assert n == prod(power + power//r for r, power in factors)
    scores = [score(y, factors) for y in range(d)]
    pass_prob = [(1+p*s)/(p+1) for s in scores]
    assert min(pass_prob) == 0 and max(pass_prob) == 1

    # Exact difference laws for each fixed Bell label, over directions.
    smallest = []
    for x, y in product(range(d), repeat=2):
        hist = Counter((a*y-b*x) % d for a, b in directions)
        true = int(x == y == 0)
        orders = [power//gcd(power, x, y) for _, power in factors]
        if prod(orders) == p:
            smallest.append((x, y))
        assert sum(c*scores[k] for k, c in hist.items()) == true*n
        second = sum(c*scores[k]**2 for k, c in hist.items()) / n
        formula = prod(local_moment(r, t) for (r, _), t in zip(factors, orders))
        assert second == formula
        if not true:
            assert second <= Q(1, p)
            assert (second == Q(1, p)) == (prod(orders) == p)
        assert sum(c*pass_prob[k] for k,c in hist.items()) == Q(n*(1+p*true), p+1)
    assert len(smallest) == p*p-1

    # Verify the order-p mixture law for each orientation. For all other
    # orders compare the full difference laws across different settings.
    target = {}
    for a, b in directions:
        hist = Counter((a*y-b*x) % d for x,y in smallest)
        assert hist[0] == p-1
        assert all(hist[y] == p for y in range(d//p, d, d//p))
        assert len(hist) == p
        law = {}
        for x,y in product(range(d), repeat=2):
            orbit = d//gcd(x, y, d)
            if orbit not in law:
                law[orbit] = Counter()
            law[orbit][(a*y-b*x) % d] += 1
        if target:
            assert target == law
        else:
            target = law
    for orbit, hist in target.items():
        for y in range(d):
            expected = Q(1)
            for r,power in factors:
                m = gcd(orbit, power)
                k = power//gcd(y, power)
                if k > m:
                    expected = Q(0)
                elif m > 1:
                    # Count a free coordinate after fixing the observed one.
                    expected *= Q(m if k == m else m-m//r, m*m-(m//r)**2)
            assert Q(hist[y], sum(hist.values())) == expected
    return n


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    dimensions = list(range(2, 33)) + [36, 42, 45, 48, 60]
    counts = [check_dimension(d) for d in dimensions]
    print(len(dimensions), 'dimensions passed', dimensions)
    print(sum(counts), 'directions,', sum(d*d for d in dimensions), 'Bell labels')
    print(sum(d*d*n for d,n in zip(dimensions,counts)), 'direction-label combinations')
    print('Exact scores, second moments, acceptance and orbit laws passed.')
