# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Integer parent checks and finite-field ranks of the Walsh marginal blocks."""

from fractions import Fraction
from itertools import combinations, product
from math import isqrt


def dot(first, second):
    return (first & second).bit_count() % 2


def sign(bit):
    return 1 - 2*(bit % 2)


def swap(x, m):
    return ((x & ((1 << m)-1)) << m) | (x >> m)


def quad(x, m):
    return dot(x & ((1 << m)-1), x >> m)


def favorable(m):
    return tuple(c for c in range(4**m) if not quad(c, m))


def rank_modulo(rows, modulus):
    pivots = {}
    for row in rows:
        row = [entry % modulus for entry in row]
        for j in range(len(row)):
            if not row[j]:
                continue
            if j not in pivots:
                inverse = pow(row[j], -1, modulus)
                pivots[j] = [inverse*entry % modulus for entry in row]
                break
            multiplier = row[j]
            row = [(entry-multiplier*previous) % modulus
                   for entry, previous in zip(row, pivots[j])]
    return len(pivots)


def inverse_infinity_norm(rows):
    columns = [list(map(Fraction, row)) + [Fraction(i == j) for j in range(3)]
               for i, row in enumerate(rows)]
    for j in range(3):
        pivot = next((i for i in range(j, 3) if columns[i][j]), None)
        if pivot is None:
            return None
        columns[j], columns[pivot] = columns[pivot], columns[j]
        divisor = columns[j][j]
        columns[j] = [entry/divisor for entry in columns[j]]
        for i in range(3):
            if i != j:
                multiplier = columns[i][j]
                columns[i] = [entry-multiplier*base
                              for entry, base in zip(columns[i], columns[j])]
    return max(sum(abs(entry) for entry in row[3:]) for row in columns)


def check_marginal_blocks():
    cases = list(product((1, 2), ((1, 1, 1), (3, 5, 7)))) + [(1, (1, 2, 2))]
    for m, coefficients in cases:
        d = 4**m
        labels = range(d)
        marks = favorable(m)
        alpha, beta, gamma = coefficients
        positions, fourier, chirps = {}, {}, {}
        for c in marks:
            positions[c] = tuple(
                isqrt(d)*alpha*(x == 0)+beta+gamma*sign(quad(x, m)+dot(c, x))
                for x in labels
            )
            pattern = tuple(sign(quad(x, m)+dot(swap(c, m), x)) for x in labels)
            fourier[c] = tuple(isqrt(d)*beta*(x == 0)+alpha+gamma*pattern[x]
                               for x in labels)
            chirps[c] = tuple(isqrt(d)*gamma*(x == 0)+alpha+beta*pattern[x]
                              for x in labels)
        kernel_dimension = 0
        inverse_bounds = []
        for a, b in product(labels, repeat=2):
            af = [
                [positions[c][x]*positions[c][x ^ b] for c in marks]
                for x in labels if x <= (x ^ b)
            ] + [
                [fourier[c][x]*fourier[c][x ^ a] for c in marks]
                for x in labels if x <= (x ^ a)
            ]
            shift = a ^ swap(b, m)
            c_rows = [
                [sign(dot(b, c))*chirps[c][x]*chirps[c][x ^ shift] for c in marks]
                for x in labels if x <= (x ^ shift)
            ]
            kernel_dimension += len(marks)-rank_modulo(af, 101)
            assert rank_modulo(af+c_rows, 101) == len(marks)
            if m == 1 and coefficients == (1, 2, 2):
                norms = [inverse_infinity_norm(rows) for rows in combinations(af+c_rows, 3)]
                inverse_bounds.append(68*min(norm for norm in norms if norm is not None))
        assert kernel_dimension == {4: 3, 16: 135}[d]
        if inverse_bounds:
            assert max(inverse_bounds) == Fraction(119, 12)


def check_two_marginal_cosets():
    for m in (1, 2, 3):
        d = 4**m
        marks = set(favorable(m))
        dimensions = {1: 0, 2: 0}
        for a, z in product(range(1, d), repeat=2):
            span = {0, a, z, a ^ z}
            dimension = 1 if len(span) == 2 else 2
            cosets = {
                min(c ^ shift for shift in span)
                for c in marks if all((c ^ shift) in marks for shift in span)
            }
            if dot(a, swap(z, m)):
                assert not cosets
            else:
                expected = Fraction(d, 2**(2*dimension+1)) + Fraction(
                    isqrt(d), 2**(dimension+1)
                )
                assert len(cosets) == expected
            dimensions[dimension] += len(cosets)
        assert dimensions == {4: {1: 3, 2: 0}, 16: {1: 45, 2: 90},
                              64: {1: 630, 2: 5670}}[d]


def accumulate(matrix, vector, coefficient=1):
    nonzero = [(x, value) for x, value in enumerate(vector) if value]
    for x, first in nonzero:
        for y, second in nonzero:
            matrix[x][y] += coefficient*first*second


def check_parent_marginals(m, coefficients, visibilities, expected_count):
    d = 4**m
    labels = range(d)
    marks = favorable(m)
    alpha, beta, gamma = coefficients
    norm_squared = None
    marginals = [[[[0]*d for _ in labels] for _ in labels] for _ in range(3)]
    reduced = [[[[0]*d for _ in labels] for _ in labels] for _ in range(2)]
    partners = {}
    for i in range(0, len(marks)-1, 2):
        first, second = marks[i:i+2]
        partners[first] = (first ^ second, 1)
        partners[second] = (first ^ second, -1)
    rays = set()
    reduced_count = 0
    for c in marks:
        seed = tuple(isqrt(d)*alpha*(x == 0)+beta+gamma*sign(quad(x, m)+dot(c, x))
                     for x in labels)
        this_norm = sum(x*x for x in seed)
        if norm_squared is None:
            norm_squared = this_norm
        assert this_norm == norm_squared
        for u, v in product(labels, repeat=2):
            moved = tuple(sign(dot(v, x ^ u))*seed[x ^ u] for x in labels)
            oriented = moved if moved[u] > 0 else tuple(-x for x in moved)
            rays.add(oriented)
            for setting, outcome in enumerate((u, v, c ^ v ^ swap(u, m))):
                accumulate(marginals[setting][outcome], moved)
            z, orientation = partners.get(c, (0, 0))
            new_coeff = 1+orientation*sign(dot(z, u)+dot(swap(z, m), v))
            reduced_count += (new_coeff > 0)
            if new_coeff:
                accumulate(reduced[0][u], moved, new_coeff)
                accumulate(reduced[1][v], moved, new_coeff)
    assert len(rays) == expected_count == d*d*len(marks)
    if m == 1:
        overlap = max(abs(sum(x*y for x, y in zip(first, second)))
                      for first, second in combinations(rays, 2))
        assert Fraction(overlap, norm_squared) == Fraction(16, 17)
        # sqrt(10^-7) < 317/10^6, an exact upper bound for the certificate.
        assert 238*Fraction(317, 10**6) + Fraction(1751, 12*10**7) < Fraction(1, 12)
    assert reduced == marginals[:2]
    assert reduced_count == d*d*((len(marks)+1)//2)
    denominator = d*len(marks)*norm_squared
    for setting, outcome, x, y in product(range(3), labels, labels, labels):
        if setting == 0:
            projector = int(x == y == outcome)
        else:
            exponent = dot(outcome, x ^ y)
            if setting == 2:
                exponent += quad(x, m)+quad(y, m)
            projector = Fraction(sign(exponent), d)
        expected = visibilities[setting]*projector
        expected += Fraction(1-visibilities[setting], d)*(x == y)
        assert marginals[setting][outcome][x][y] == denominator*expected


def check_worked_examples():
    check_parent_marginals(1, (1, 2, 2),
                           (Fraction(19, 51), Fraction(32, 51), Fraction(32, 51)), 48)
    check_parent_marginals(2, (1, 1, 1), (Fraction(7, 15),)*3, 2560)
    assert 64**2 * (64+isqrt(64)) // 2 == 147456


if __name__ == "__main__":
    for check in (check_marginal_blocks, check_two_marginal_cosets, check_worked_examples):
        check()
        print(f"PASS {check.__name__}")
