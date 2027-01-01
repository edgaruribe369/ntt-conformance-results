#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Verify deterministic coset capacities against exhaustive small coset instances."""

from fractions import Fraction
from itertools import combinations, product


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def sign(z):
    return (z > 0) - (z < 0)


def compare(left, right, p):
    a, b = left[0] - right[0], left[1] - right[1]
    if not a or not b or sign(a) == sign(b):
        return sign(a) or sign(b)
    return sign(a * a - p * b * b) * sign(a)


def largest(left, right, p):
    return right if left is None or compare(right, left, p) > 0 else left


def weighted_size(p, h, m=1):
    """Return m/sqrt(p**h) as an element of Q(sqrt(p))."""
    if h % 2:
        return Fraction(0), Fraction(m, p**((h + 1) // 2))
    return Fraction(m, p**(h // 2)), Fraction(0)


def cardinality_dp(p, length, messages):
    capacity = p**length
    table = [[None] * (messages + 1) for _ in range(capacity + 1)]
    table[0][0] = Fraction(0), Fraction(0)
    best = table[0][0]
    for h in range(length + 1):
        size = p**h
        full = weighted_size(p, h, size)
        for covered in range(size, capacity + 1):
            for count in range(1, messages + 1):
                prev = table[covered - size][count - 1]
                if prev is not None:
                    table[covered][count] = largest(
                        table[covered][count], add(prev, full), p
                    )
        for covered, row in enumerate(table):
            residue = capacity - covered
            for count, value in enumerate(row):
                if value is None:
                    continue
                best = largest(best, value, p)
                if residue < size and count < messages and residue:
                    best = largest(best, add(value, weighted_size(p, h, residue)), p)
    return best


def groups_cyclic(p, length):
    size = p**length
    return list({
        frozenset(range(start, size, step))
        for step in (p**h for h in range(length + 1))
        for start in range(step)
    })


def groups_elementary(p, length):
    shape = tuple(product(range(p), repeat=length))
    zero = (0,) * length
    groups = {frozenset([zero])}
    for direction in shape:
        line = [tuple(k * x % p for x in direction) for k in range(p)]
        groups |= {
            frozenset(tuple((x + y) % p for x, y in zip(u, v))
                      for u in subgroup for v in line)
            for subgroup in groups
        }
    pos = {x: i for i, x in enumerate(shape)}
    return list({
        frozenset(pos[tuple((a + b) % p for a, b in zip(x, y))]
                  for y in subgroup)
        for subgroup in groups
        for x in shape
    })


def brute(p, length, messages, cosets):
    weights = [Fraction(0), Fraction(0)]
    size = p**length
    logarithm = {p**h: h for h in range(length + 1)}
    best = tuple(weights)
    for chosen in combinations(cosets, messages):
        smallest = [size + 1] * size
        for coset in chosen:
            for label in coset:
                smallest[label] = min(smallest[label], len(coset))
        score = tuple(weights)
        for s in smallest:
            if s <= size:
                score = add(score, weighted_size(p, logarithm[s]))
        best = largest(best, score, p)
    return best


if __name__ == "__main__":
    count = 0
    for p, length, cosets in [
        (2, 3, groups_cyclic(2, 3)),
        (2, 3, groups_elementary(2, 3)),
        (3, 2, groups_cyclic(3, 2)),
        (3, 2, groups_elementary(3, 2)),
        (5, 1, groups_cyclic(5, 1)),
    ]:
        for m in range(1, min(p**length, 4) + 1):
            assert cardinality_dp(p, length, m) == brute(p, length, m, cosets)
            count += 1
    assert cardinality_dp(3, 1, 2) == (Fraction(1), Fraction(2, 3))
    assert cardinality_dp(5, 1, 4) == (Fraction(4), Fraction(0))
    print(f"Verified exact capacities on {count} exhaustive cyclic and elementary cases.")
