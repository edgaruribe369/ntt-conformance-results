# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exhaustively check the finite-party Gram valuation laws on small rings."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product


def valuation(x, p, depth):
    for exponent in range(depth):
        if x % p:
            return exponent
        x //= p
    return depth


def pairing(left, right, side):
    return sum(left[i] * right[i + side] - left[i + side] * right[i]
               for i in range(side))


def clipped_geometric_sum(p, depth, rates):
    law = {0: Fraction(1)}
    for rate in rates:
        ratio = Fraction(1, p**rate)
        next_law = Counter()
        for value, mass in law.items():
            for length in range(depth):
                next_law[min(depth, value + length)] += mass * (1 - ratio) * ratio**length
            next_law[depth] += mass * ratio**depth
        law = next_law
    return law


def check_even_gram(p, depth, side, count):
    """Compute the Pfaffian directly for two or four random columns."""
    assert count in (2, 4) and count <= 2 * side
    modulus = p**depth
    vectors = list(product(range(modulus), repeat=2 * side))
    histogram = Counter()
    for columns in product(vectors, repeat=count):
        entries = [pairing(columns[i], columns[j], side)
                   for i, j in combinations(range(count), 2)]
        if count == 4:
            a, b, c, d, e, f = entries
            pfaffian = a * f - b * e + c * d
        else:
            pfaffian = entries[0]
        histogram[valuation(pfaffian, p, depth)] += 1
    actual = {i: Fraction(n, len(vectors)**count) for i, n in histogram.items()}
    rates = list(range(1, count, 2))
    rates.extend(range(2 * side, 2 * side - count, -2))
    assert actual == clipped_geometric_sum(p, depth, rates)
    return len(vectors)**count


def check_saturated_side(p, depth, columns):
    """Compute all maximal alternating Pfaffians for one retained site."""
    assert columns >= 2
    modulus = p**depth
    vectors = list(product(range(modulus), repeat=2))
    histogram = Counter()
    for frame in product(vectors, repeat=columns):
        value = min(valuation(pairing(x, y, 1), p, depth)
                    for x, y in combinations(frame, 2))
        histogram[value] += 1
    actual = {i: Fraction(n, len(vectors)**columns) for i, n in histogram.items()}
    assert actual == clipped_geometric_sum(p, depth, range(columns - 1, columns + 1))
    return len(vectors)**columns


if __name__ == "__main__":
    checks = [check_even_gram(*case)
              for case in ((2, 2, 1, 2), (2, 3, 1, 2), (2, 2, 2, 2),
                           (2, 1, 2, 4), (3, 2, 1, 2), (3, 1, 2, 2))]
    checks.extend(check_saturated_side(*case) for case in ((2, 2, 3), (2, 2, 4), (3, 1, 3)))
    print(f"PASS {len(checks)} finite-party valuation laws ({sum(checks):,} matrices)")
