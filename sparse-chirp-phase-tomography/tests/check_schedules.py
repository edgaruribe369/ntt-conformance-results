# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Independent exact checks of sparse parity-phase allocations."""
from fractions import Fraction
from itertools import product
from math import comb, isqrt


def dot(u, v):
    return (u & v).bit_count() % 2


def baseline(m, u, v):
    s = 1 << m
    if u == v == 0:
        return Fraction(1)
    if dot(u, v):
        return Fraction(0)
    j_u = ((u & (s - 1)) << m) | (u >> m)
    if u == 0 or v == 0 or v == j_u:
        return Fraction(s*s+7*s+18, 9*(s+1)*(s+2))
    return Fraction(4*(s+3), 3*(s+1)*(s+2)**2)


def mixed_eigenvalue(m, u, v, p):
    return sum(weight * baseline(m, u, v ^ (a if dot(a, u) else 0))
               for a, weight in p.items())


def minimum(m, allocation):
    d = 1 << (2 * m)
    assert all(weight > 0 for weight in allocation.values())
    assert sum(allocation.values()) == 1
    return min(mixed_eigenvalue(m, u, v, allocation)
               for u, v in product(range(d), repeat=2) if u or v)


def bias(d, allocation):
    return max(abs(sum(weight * (1 - 2 * dot(u, a))
                       for a, weight in allocation.items()))
               for u in range(1, d))


def lagrangian_examples():
    examples = [
        (2, 13, Fraction(7, 122), Fraction(19, 61), Fraction(77, 2745)),
        (3, 57, Fraction(11, 764), Fraction(37, 191), Fraction(1133, 128925)),
    ]
    for m, support, q, p0, expected in examples:
        s = 1 << m
        d = s*s
        p = {a: q for a in range(s, d)}
        p[0] = p0
        assert len(p) == support and sum(p.values()) == 1
        low = baseline(m, 1, 2)
        boost = baseline(m, 0, 1) - low
        B = (d-s)*low/2 + boost
        assert q == low/(B+d*low/2)
        assert minimum(m, p) == expected == q*B > low/2


def half_and_full_examples():
    for m, expected in [(2, Fraction(91, 2700)), (3, Fraction(77, 7695))]:
        r = 1 << m
        d = r * r
        low = baseline(m, 1, 2)
        normalizer = d // 2 + r
        plateau = {a: Fraction(1, normalizer) for a in range(d)
                   if not dot(a & (r - 1), a >> m)}
        plateau[0] += Fraction(r, 2 * normalizer)
        assert len(plateau) == (d + r) // 2
        assert minimum(m, plateau) == low / 2

        odd_average_factor = 2 * (1 - baseline(m, 0, 1)) / d
        t = 2 * low / (d * (low + odd_average_factor))
        optimal = dict.fromkeys(range(1, d), t)
        optimal[0] = 1 - (d - 1) * t
        assert minimum(m, optimal) == expected

        perturbed = optimal.copy()
        perturbed[0] += t / 3
        perturbed[1] -= t / 3
        loss = expected - minimum(m, perturbed)
        assert loss > 0
        square_distance = sum((perturbed[a] - optimal[a]) ** 2 for a in range(d))
        assert square_distance <= 4 * loss**2 * (d - 1) / (d * low**2)


def field_product(a, b, degree, modulus):
    bound = 1 << degree
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a & bound:
            a ^= modulus
    return result


def graph_examples():
    fields = [(3, 0b1011), (4, 0b10011), (5, 0b100101)]
    for degree, modulus in fields:
        s = 1 << degree

        def mul(a, b):
            return field_product(a, b, degree, modulus)

        def trace(a):
            out = 0
            for _ in range(degree):
                out ^= a
                a = mul(a, a)
            assert out in (0, 1)
            return out

        logs = [trace(a) for a in range(s)]
        cubic = [mul(mul(x, x), x) for x in range(s)]
        peak = max(abs(sum(1 - 2*logs[mul(a, x) ^ mul(b, cubic[x])]
                           for x in range(s)))
                   for a, b in product(range(s), repeat=2) if a or b)
        assert peak == isqrt(s*(2 if degree % 2 else 4))
        if degree == 3:
            allocation = {x | (cubic[x] << degree): Fraction(1, s) for x in range(s)}
            assert bias(s * s, allocation) == Fraction(1, 2)
            assert minimum(degree, allocation) == Fraction(11, 2700)


def affine_circuit_examples():
    for n in (6, 8, 10):
        d = 1 << n
        masks = [0, *(1 << j for j in range(n)), d - 1]
        assert len(set(masks)) == n + 2 <= d // 4
        hamming_weights = [sum(dot(u, a) for a in masks) for u in range(1, d)]
        assert min(hamming_weights) == 2
        assert max(hamming_weights) == len(masks) - 2
        assert all(weight % 2 == 0 for weight in hamming_weights)


def weighted_sparse_examples():
    examples = [
        {0: Fraction(1, 4), 1: Fraction(1, 4), 2: Fraction(1, 4), 4: Fraction(1, 4)},
        dict(zip((0, 1, 2, 4, 8, 16, 32, 63),
                 (Fraction(j, 36) for j in range(1, 9)))),
    ]
    for p in examples:
        d = 64
        beta = bias(d, p)
        assert minimum(3, p) == baseline(3, 1, 2) * (1 - beta) / 2
        for power in range(1, 5):
            assert comb(len(p) + power - 1, power) * (1 + (d - 1) * beta**(2*power)) >= d


if __name__ == "__main__":
    lagrangian_examples()
    half_and_full_examples()
    graph_examples()
    affine_circuit_examples()
    weighted_sparse_examples()
    print("PASS exact sparse, half-threshold, Lagrangian, and unrestricted schedules")
