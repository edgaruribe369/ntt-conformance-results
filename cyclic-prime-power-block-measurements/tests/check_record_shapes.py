# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exhaustive exact check of measured-record subgroup shapes."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement, product
from math import prod


def symmetric_and_rectangular(size, rows, modulus):
    """Generate a symmetric square block and an independent bottom block."""
    positions = [(i, j) for i in range(size) for j in range(i, size)]
    for entries in product(range(modulus), repeat=len(positions)):
        symmetric = [[0] * size for _ in range(size)]
        for (i, j), entry in zip(positions, entries):
            symmetric[i][j] = symmetric[j][i] = entry
        for bottom in product(product(range(modulus), repeat=size), repeat=rows):
            yield symmetric + list(bottom)


def kernel_vectors(matrix, vectors, modulus):
    for vector in vectors:
        if all(sum(x*y for x, y in zip(row, vector)) % modulus == 0 for row in matrix):
            yield vector


def log_power(value, p):
    exponent = 0
    while value > 1:
        assert value % p == 0
        value //= p
        exponent += 1
    return exponent


def divisible_by(value, p, max_depth):
    if value == 0:
        return max_depth
    valuation = 0
    while value % p == 0:
        valuation += 1
        value //= p
    return valuation


def shape_from_kernel(kernel, ell, p, s):
    """Recover the shape of the full R_s preimage of a kernel over R_{s-1}."""
    def minimum_depth(vector):
        return min((divisible_by(k, p, s - 1) for k in vector), default=s - 1)

    depth_counts = Counter(map(minimum_depth, kernel))
    logs = [0]
    for j in range(1, s + 1):
        killed = p**ell * sum(count for depth, count in depth_counts.items() if depth >= s - j)
        logs.append(log_power(killed, p))
    layers = [current - previous for previous, current in zip(logs, logs[1:])]
    layers.append(0)
    return tuple(j for j in reversed(range(1, s + 1))
                 for _ in range(layers[j-1] - layers[j]))


def overlap_weights(p, n, m):
    weights = {0: Fraction(1)}
    for j in range(m + 1, n + 1):
        updated = defaultdict(Fraction)
        for ell, weight in weights.items():
            updated[ell] += weight * Fraction(p**j, p**j + 1)
            updated[ell + 1] += weight * Fraction(1, p**j + 1)
        weights = updated
    return weights


def direct_record_shapes(p, s, n, m):
    """Count shapes from exact congruence solutions in each adapted chart."""
    output = defaultdict(Fraction)
    modulus = p**(s - 1)
    for ell, overlap_weight in overlap_weights(p, n, m).items():
        counts = Counter()
        vectors = list(product(range(modulus), repeat=ell))
        for matrix in symmetric_and_rectangular(ell, m, modulus):
            kernel = kernel_vectors(matrix, vectors, modulus)
            counts[shape_from_kernel(kernel, ell, p, s)] += 1
        for shape, count in counts.items():
            output[shape] += overlap_weight * Fraction(count, counts.total())
    return dict(output)


def phi(p, count):
    return prod(1 - Fraction(1, p**i) for i in range(1, count + 1))


def embeddings_quotient(p, h, shape):
    r = len(shape)
    lengths = Counter(shape)
    size_of_end = p**sum(
        sum(length >= j for length in shape)**2 for j in range(1, max(shape, default=0) + 1)
    )
    size_of_aut = size_of_end * prod(phi(p, multiplicity) for multiplicity in lengths.values())
    embeddings = p**(h*(sum(shape)-r)) * prod(p**h - p**i for i in range(r))
    result = embeddings / Fraction(size_of_aut)
    assert result.denominator == 1
    return result.numerator


@cache
def injectivity_probability(p, m, cols):
    if cols == 0:
        return Fraction(1)
    vectors = list(product(range(p), repeat=cols))
    success = 0
    for matrix in symmetric_and_rectangular(cols, m, p):
        if len(list(kernel_vectors(matrix, vectors, p))) == 1:
            success += 1
    return Fraction(success, p**(cols*(cols+1)//2 + m*cols))


def product_law(p, s, n, m):
    h = n - m
    output = {}
    for r in range(h + 1):
        field_disjoint = prod(Fraction(p**j, p**j + 1) for j in range(m + 1, n-r + 1))
        for increasing in combinations_with_replacement(range(1, s + 1), r):
            shape = tuple(reversed(increasing))
            containment = prod(
                Fraction(1, (p**(n-i) + 1) * p**((n-i)*(length-1)))
                for i, length in enumerate(shape)
            )
            multiplicities = Counter(length for length in shape if length < s)
            success = prod(injectivity_probability(p, m, b) for b in multiplicities.values())
            output[shape] = embeddings_quotient(p, h, shape) * containment * field_disjoint * success
    assert sum(output.values()) == 1
    return output


def mean_record_size(p, s, n, m):
    h = n - m
    return 1 + Fraction(p**h - 1, p**n + 1) * sum(Fraction(1, p**(m*j)) for j in range(s))


def projection_profile_and_deficit(matrix, ell, p, s, m, measured_vectors, kept_vectors):
    """Construct the quotient labels literally from the graph chart."""
    modulus = p**(s - 1)
    observed = defaultdict(set)
    for u in measured_vectors:
        constraint = tuple(-sum(x*y for x, y in zip(row, u)) % modulus for row in matrix[:ell])
        z = tuple(p * (sum(x*y for x, y in zip(row, u)) % modulus) for row in matrix[ell:])
        observed[constraint].add(z)
    output_labels = set()
    for x in kept_vectors:
        constraint = tuple(sum(matrix[ell+j][i]*x[j] for j in range(m)) % modulus for i in range(ell))
        output_labels.update(x + z for z in observed.get(constraint, ()))
    assert len(output_labels) == p**(s*m)
    counts = [
        len({tuple(value % p**j for value in label) for label in output_labels})
        for j in range(s // 2 + 1)
    ]
    logs = [log_power(value, p) for value in counts]
    running = [0] + [current - previous for previous, current in zip(logs, logs[1:])] + [m]
    profile = tuple(t for t in range(s // 2 + 1) for _ in range(running[t+1] - running[t]))
    kernel = sum(1 for _ in kernel_vectors(matrix, measured_vectors, modulus))
    return profile, ell + log_power(kernel, p)


def check_feasible_projection_profiles(p, s, n, m):
    h = n - m
    direct = defaultdict(Fraction)
    modulus = p**(s - 1)
    kept_vectors = list(product(range(p**s), repeat=m))
    for ell, overlap_mass in overlap_weights(p, n, m).items():
        measured_vectors = list(product(range(modulus), repeat=ell))
        counts = Counter(
            projection_profile_and_deficit(matrix, ell, p, s, m, measured_vectors, kept_vectors)
            for matrix in symmetric_and_rectangular(ell, m, modulus)
        )
        for pair, count in counts.items():
            direct[pair] += overlap_mass * Fraction(count, counts.total())
    expected = {
        (profile, deficit)
        for profile in combinations_with_replacement(range(s // 2 + 1), m)
        if sum(t > 0 for t in profile) <= h
        for deficit in range(sum(profile), s*h - sum(profile) + 1)
    }
    assert set(direct) == expected
    if (p, s, n, m) == (2, 3, 3, 1):
        nonfree = tuple(direct[(1,), j] for j in range(1, 6))
        assert nonfree == tuple(Fraction(1, i) for i in (15, 48, 384, 1536, 15360))
        assert sum(nonfree) == Fraction(93, 1024)
        print("PASS three-octit joint law, nonfree total 93/1024")
    print(f"PASS p={p}, depth={s}, input={n}, retained={m}, feasible profile/deficit pairs={len(direct)}")


if __name__ == "__main__":
    cases = [
        (2, 1, 4, 2),
        (2, 2, 4, 2),
        (2, 3, 3, 1),
        (2, 3, 4, 2),
        (2, 4, 3, 1),
        (3, 2, 3, 1),
        (3, 3, 3, 1),
        (5, 3, 2, 1),
    ]
    for p, s, n, m in cases:
        direct = direct_record_shapes(p, s, n, m)
        formula = product_law(p, s, n, m)
        assert direct == {shape: mass for shape, mass in formula.items() if mass}
        assert sum(mass*p**sum(shape) for shape, mass in formula.items()) == mean_record_size(p, s, n, m)
        print(f"PASS p={p}, depth={s}, input={n}, retained={m}, shapes={len(direct)}")
        if (p, s, n, m) == (2, 3, 3, 1):
            print(sorted(direct.items()))


    for p, s, n, m in ((2, 2, 4, 2), (2, 3, 3, 1), (3, 2, 3, 1)):
        check_feasible_projection_profiles(p, s, n, m)
