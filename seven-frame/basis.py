# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact Gram matrices and conditional outcome checks for the seven-qubit family.

No dependencies. Bit zero is the low bit. Entries of each unnormalized column
are integer multiples of sqrt(u) or sqrt(x), with 30 u + 2 x = 1.
The state construction is from Lewis, arXiv:2611.05757v1, Section 5.
"""
from itertools import combinations, product

PHASE = (0, 1, 3, 6, 7, 4, 5, 2)


def sign(x, y):
    """Return (-1)^(x dot y) on binary masks."""
    return -1 if (x & y).bit_count() % 2 else 1


def seed():
    """Map each occupied word to coefficients of sqrt(u) and sqrt(x)."""
    cycle = (1, 3, 2, 4, 5, 1)
    edges = {frozenset(pair) for pair in zip(cycle, cycle[1:])}
    amplitudes = {63: (0, 1), 64: (0, 1)}
    for pair in combinations(range(6), 2):
        k = sum(1 << j for j in pair)
        s = -1 if frozenset(pair) in edges else 1
        amplitudes[k] = (s, 0)
        amplitudes[k ^ 127] = (-s, 0)
    return amplitudes


def column(psi, t, b):
    """Apply X(t) Z(8 p(floor(t/8)) + 64 b)."""
    mask = 8 * PHASE[t >> 3] + 64 * b
    return {word ^ t: (a*sign(word, mask), c*sign(word, mask))
            for word, (a, c) in psi.items()}


def inner(left, right):
    """Return the exact coefficients of u, sqrt(ux), x."""
    u = cross = x = 0
    for word, (a, c) in left.items():
        d, f = right.get(word, (0, 0))
        u += a*d
        cross += a*f + c*d
        x += c*f
    return u, cross, x


def conditional(psi, outcome, high):
    """Project onto three X outcomes and high Z bit, omitting 1/sqrt(8)."""
    v = {}
    for word, (a, c) in psi.items():
        if word >> 6 == high:
            k = (word >> 3) & 7
            d, f = v.get(k, (0, 0))
            v[k] = (d + a*sign(word, outcome), f + c*sign(word, outcome))
    return v


def main():
    if not __debug__:
        raise SystemExit('Enable assertions')
    for m in range(4):
        for q, r in combinations(range(1 << m), 2):
            assert sign(q ^ r, PHASE[q] ^ PHASE[r]) == -1
    psi = seed()
    for h, b in product(range(8), range(2)):
        v = conditional(psi, h, b)
        # After the omitted normalization this is (15 u + x)/8 = 1/16.
        assert inner(v, v) == (15, 0, 1)
    basis = [column(psi, t, b) for t, b in product(range(64), range(2))]
    for i, j in product(range(128), repeat=2):
        gram = inner(basis[i], basis[j])
        assert gram == ((30, 0, 2) if i == j else (0, 0, 0))
    print('All 16 projections and 16384 Gram entries verified symbolically.')


if __name__ == '__main__':
    main()
