# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact checks of the finite endpoint transforms and norm-weight ordering."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from math import prod

from check_contractions import chain_mass, exact_decimal, swap


def minus_product(q, n):
    return prod(1 - Fraction(1, q**i) for i in range(1, n+1))


def plus_product(q, n):
    return prod(1 + Fraction(1, q**i) for i in range(1, n+1))


def moment_product(q, p, n):
    return prod((1 + Fraction(q)**(p-1-i))/(1 + Fraction(q)**(-i))
                for i in range(1, n+1))


def stripped_character(q, p, r, j):
    if r > j:
        return Fraction(0)
    return swap(r, j, q)[r] / moment_product(q, p, r+j)


def forced_character(q, r, j):
    return stripped_character(q, 0, r, j)/(1+Fraction(1, q))


def rank_coefficient(q, r, k):
    h = r-k
    return ((-1)**h * Fraction(1, q**(h*(h-1)//2)) * plus_product(q, r+k)
            * (1+Fraction(1, q**(2*r+1)))
            / (minus_product(q*q, k)*minus_product(q, h)))


def normalization_coefficient(q, r):
    return (-1)**r * Fraction(1, q**(r*r)) * (1+Fraction(1, q**(2*r+1)))


def evaluate_spectral(q, widths):
    maximum = min(widths)
    adjacent = prod(1+Fraction(1, q**(left+right+1))
                    for left, right in zip(widths, widths[1:]))
    characters = [prod(forced_character(q, r, b) for b in widths)
                  for r in range(maximum+1)]
    result = {}
    for k in range(maximum+1):
        result[k] = adjacent * sum(rank_coefficient(q, r, k)*characters[r]
                                   for r in range(k, maximum+1))
    survival = adjacent * sum(normalization_coefficient(q, r)*characters[r]
                              for r in range(maximum+1))
    assert survival == sum(result.values())
    return result


def weighted_chain(q, p, widths):
    mass = {widths[0]: Fraction(1)}
    for left, right in zip(widths, widths[1:]):
        updated = Counter()
        physical_factor = moment_product(q, p, left+right)
        for j, probability in mass.items():
            weight = probability*physical_factor / moment_product(q, p, j+right)
            for x, transition in swap(j, right, q).items():
                updated[x] += weight*transition
        mass = updated
    return mass


def integer_moment(q, p, widths):
    coefficients = [Fraction(1)]
    for k in range(1, p):
        updated = [Fraction(0)]*(k+1)
        for r, weight in enumerate(coefficients):
            scale = q**r + q**(k-r-1)
            updated[r] += weight*Fraction(q**r, scale)
            updated[r+1] += weight*Fraction(q**(k-r-1), scale)
        coefficients = updated
    assert sum(coefficients) == 1
    scale = prod(1+Fraction(q)**(i-left-right)
                 for left, right in zip(widths, widths[1:]) for i in range(p-1))
    total = Fraction(0)
    for r, weight in enumerate(coefficients):
        polynomial = Fraction(1)
        for b in widths:
            polynomial *= prod(1-Fraction(q)**(i-b) for i in range(r))
            polynomial *= prod(1+Fraction(q)**(i-b) for i in range(p-1-r))
        total += weight*polynomial
    return total/scale


def check_formulae():
    for q, a, b, c in product((2, 3, 5), range(5), range(5), range(5)):
        widths = (a, b, c)
        assert evaluate_spectral(q, widths) == chain_mass(widths, a, q)
        masses = [weighted_chain(q, p, widths) for p in range(4)]
        for low, high in zip(masses, masses[1:]):
            for x, y in product(range(min(widths)+1), repeat=2):
                if x < y:
                    assert high[x]*low[y] >= high[y]*low[x]
        factors = [Fraction(1, q**width) for width in widths]
        expected = (prod(1+f for f in factors) + prod(1-f for f in factors))
        expected /= 2*prod(1+x*y for x, y in zip(factors, factors[1:]))
        assert sum(masses[2].values()) == expected
        for p in range(1, 4):
            assert sum(masses[p].values()) == integer_moment(q, p, widths)
    for q, p, a, b, r in product((2, 3, 5), range(4), range(5), range(5), range(5)):
        row = swap(a, b, q)
        lhs = sum(mass*stripped_character(q, p, r, j) for j, mass in row.items())
        lhs /= moment_product(q, p, a+b)
        assert lhs == stripped_character(q, p, r, a)*stripped_character(q, p, r, b)


def check_critical_series():
    with localcontext() as context:
        context.prec = 60
        for q, expected in ((2, '0.5370864138372'), (3, '0.455801002933')):
            factors = [(-exact_decimal(Fraction(q**r-Fraction(1, q**(r+1)), q-1))).exp()
                       for r in range(20)]
            accepted = sum(exact_decimal(normalization_coefficient(q, r))*value
                           for r, value in enumerate(factors))
            rank_zero = sum(exact_decimal(rank_coefficient(q, r, 0))*value
                            for r, value in enumerate(factors))
            assert abs(1-rank_zero/accepted-Decimal(expected)) < Decimal('1e-12')


if __name__ == "__main__":
    check_formulae()
    check_critical_series()
    print("PASS finite spectra, norm transforms, stochastic ordering, and critical series")
