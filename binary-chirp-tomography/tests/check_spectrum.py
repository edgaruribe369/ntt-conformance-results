# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Verify the binary chirp frame spectrum by direct integer character sums."""

from collections import Counter
from fractions import Fraction
from itertools import product


def dot(x, y):
    return (x & y).bit_count() % 2


def swap(x, m):
    mask = (1 << m) - 1
    return ((x & mask) << m) | (x >> m)


def quadratic(x, m):
    return dot(x & ((1 << m) - 1), x >> m)


def sign(x):
    return 1 - 2*(x % 2)


def direct_spectrum(m, coefficients):
    a, b, g = coefficients
    r = 1 << m
    d = r**2
    labels = range(d)
    marks = [c for c in labels if not quadratic(swap(c, m), m)]
    chars = [[sign(dot(v, x)) for x in labels] for v in labels]
    chirps = [[sign(quadratic(x, m) + dot(c, x)) for x in labels] for c in marks]
    seeds = [[r*a*(x == 0) + b + g*chirp[x] for x in labels] for chirp in chirps]
    norm = d*(a*a + b*b + g*g) + 2*r*(a*b + a*g + b*g)
    mu = Fraction(1, r+1)
    expected_generic = 4*(Fraction(d, norm))**2/d*(
        (a*b)**2 + (a*g)**2 + (b*g)**2
        + 2*mu*(a*b*a*g + a*b*b*g + a*g*b*g)
    )

    def special(first, second, third):
        big = Fraction(first**2*d + 2*r*first*(second+third), norm)
        small = Fraction(2*r*second*third, norm)
        return big**2 + small**2 + 2*mu*big*small

    counts = Counter()
    for u, v in product(labels, repeat=2):
        squares = 0
        for seed, chirp in zip(seeds, chirps):
            value = sum(seed[x]*seed[x ^ u]*chars[v][x] for x in labels)
            formula = 0
            if not dot(u, v):
                formula = d*(
                    a*a*(u == 0) + b*b*(v == 0) + g*g*chirp[u]*(v == swap(u, m))
                ) + 2*r*(a*b + a*g*chirp[u] + b*g*chirp[swap(v, m)])
            assert value == formula
            squares += value**2
        actual = Fraction(squares, len(marks)*norm**2)
        counts[actual] += 1
        if dot(u, v):
            assert actual == 0
        elif u == v == 0:
            assert actual == 1
        elif u == 0:
            assert actual == special(a, b, g)
        elif v == 0:
            assert actual == special(b, a, g)
        elif v == swap(u, m):
            assert actual == special(g, a, b)
        else:
            assert actual == expected_generic
    assert counts[0] == d*(d-1)//2
    assert sum(value*count for value, count in counts.items()) == d
    return counts


def check_examples():
    expected = ({
        Fraction(0): 6, Fraction(1, 3): 9, Fraction(1): 1,
    }, {
        Fraction(0): 120, Fraction(7, 135): 90,
        Fraction(31, 135): 45, Fraction(1): 1,
    }, {
        Fraction(0): 2016, Fraction(11, 675): 1890,
        Fraction(23, 135): 189, Fraction(1): 1,
    })
    for m, spectrum in enumerate(expected, start=1):
        assert direct_spectrum(m, (1, 1, 1)) == spectrum
        unequal = direct_spectrum(m, (3, 5, 7))
        assert min(v for v in unequal if v) < min(v for v in spectrum if v)
        print(f"PASS dimension {4**m}: exact equal and unequal spectra")


if __name__ == "__main__":
    check_examples()
