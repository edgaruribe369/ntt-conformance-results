# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Finite exact checks and certified depth-tail intervals for cyclic negativity."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def partitions(total, max_part):
    if total == 0:
        yield ()
        return
    for head in range(min(total, max_part), 0, -1):
        for remainder in partitions(total - head, head):
            yield (head,) + remainder


def group_weight(q, parts, imbalance):
    """Return 1/(|G|^imbalance |Aut G|) without the normalizing product."""
    exponent = imbalance * sum(parts)
    exponent += sum(sum(part >= layer for part in parts)**2
                    for layer in range(1, max(parts, default=0) + 1))
    factors = prod(1 - q**i for count in Counter(parts).values() for i in range(1, count + 1))
    return q**exponent / factors


def check_mark_moments():
    # For gamma >= 1, E |G| = 1/(1-q^gamma), so discarded mass is at most
    # q^(cutoff+1)/(1-q^gamma). Replacing c_infinity by c_64 changes its value
    # by at most q^64/(p-1). The unnormalized total weight is below 4 since
    # c_infinity >= Phi_p(infinity) >= (1-1/2)(1-1/4)(1-1/4) > 1/4.
    cutoff = 18
    for p in (2, 3):
        q = F(1, p)
        for gamma in (2, 3):
            observed = [F(0)] * 5
            for size in range(cutoff + 1):
                for parts in partitions(size, size):
                    weight = group_weight(q, parts, gamma)
                    for k in range(len(observed)):
                        observed[k] += weight * (1 - q**sum(max(length - k, 0) for length in parts))
            finite_normalizer = prod(1 - q**i for i in range(gamma + 1, 65))
            bound = q**(cutoff + 1) / (1 - q**gamma) + 4*q**64/(p-1)
            for k, value in enumerate(observed):
                assert abs(finite_normalizer*value-q**((gamma+1)*(k+1))) <= bound
    print("PASS marked element tails from explicit abelian p-group partitions")


def alt_matrices(size, modulus):
    cells = list(combinations(range(size), 2))
    for entries in product(range(modulus), repeat=len(cells)):
        rows = [[0]*size for _ in range(size)]
        for (i, j), value in zip(cells, entries):
            rows[i][j] = value
            rows[j][i] = -value % modulus
        yield rows


def field_rank(matrix, p):
    data = [list(row) for row in matrix]
    if not data:
        return 0
    row = 0
    for col in range(len(data[0])):
        pivot = next((i for i in range(row, len(data)) if data[i][col] % p), None)
        if pivot is None:
            continue
        data[row], data[pivot] = data[pivot], data[row]
        inv = pow(data[row][col], -1, p)
        for i in range(row+1, len(data)):
            factor = data[i][col]*inv % p
            data[i] = [(x - factor*y) % p for x, y in zip(data[i], data[row])]
        row += 1
    return row


def check_good_frames():
    """Enumerate primitive local field frames at prescribed Gram form."""
    for p, width, count in ((2, 1, 2), (2, 2, 3), (3, 1, 2), (3, 2, 2)):
        q = F(1, p)
        vectors = tuple(product(range(p), repeat=2*width))
        good = Counter()
        for columns in product(vectors, repeat=count):
            if field_rank(columns, p) != count:
                continue
            gram = tuple(sum(x[k]*y[width+k] - x[width+k]*y[k]
                             for k in range(width)) % p
                         for x, y in combinations(columns, 2))
            good[gram] += 1
        cells = list(combinations(range(count), 2))
        for gram in alt_matrices(count, p):
            symplectic_pairs = field_rank(gram, p)//2
            occupied_width = count - symplectic_pairs
            probability_factor = prod(1-q**(2*(width-i)) for i in range(occupied_width))
            cardinality = p**(2*width*count-count*(count-1)//2)*probability_factor
            assert cardinality == good[tuple(gram[i][j] for i, j in cells)]
    print("PASS prescribed local Gram counts over the field")


def image_log_prime_square(matrix, p):
    """Exact image size via unit pivots and the rank of the remaining p block."""
    modulus = p*p
    data = [[entry % modulus for entry in row] for row in matrix]
    exponent = 0
    while data:
        entry = next(((i, j) for i, row in enumerate(data)
                      for j, value in enumerate(row) if value % p), None)
        if entry is None:
            return exponent + field_rank([[value//p for value in row] for row in data], p)
        i, j = entry
        data[0], data[i] = data[i], data[0]
        for row in data:
            row[0], row[j] = row[j], row[0]
        inv = pow(data[0][0], -1, modulus)
        data = [[(row[k] - row[0]*inv*data[0][k]) % modulus
                 for k in range(1, len(row))] for row in data[1:]]
        exponent += 2
    return exponent


def alt_rank_law(p, count):
    denominator = p**(count*(count-1)//2)
    return {rank: F(mass, denominator) for rank, mass in
            Counter(field_rank(matrix, p) for matrix in alt_matrices(count, p)).items()}


def rectangular_rank_law(p, rows, cols):
    states = Counter()
    for entries in product(range(p), repeat=rows*cols):
        matrix = [entries[i*cols:(i+1)*cols] for i in range(rows)]
        states[field_rank(matrix, p)] += 1
    return {rank: F(mass, p**(rows*cols)) for rank, mass in states.items()}


def check_depth_two():
    for p, full, short in ((2, 2, 2), (2, 3, 1), (2, 1, 3), (3, 2, 1), (3, 1, 2)):
        observed = Counter()
        for a in alt_matrices(full, p*p):
            for entries in product(range(p), repeat=full*short):
                b = [entries[i*short:(i+1)*short] for i in range(full)]
                matrix = [row + [p*x for x in b[i]] for i, row in enumerate(a)]
                matrix += [[-p*b[i][j] for i in range(full)] + [0]*short
                           for j in range(short)]
                power = image_log_prime_square(matrix, p)
                assert power % 2 == 0
                observed[power//2] += 1
        expected = defaultdict(F)
        for rank, a_mass in alt_rank_law(p, full).items():
            for k, b_mass in rectangular_rank_law(p, full-rank, short).items():
                for residual, c_mass in alt_rank_law(p, full-rank-k).items():
                    expected[rank+k+residual//2] += a_mass*b_mass*c_mass
        total = sum(observed.values())
        assert {degree: F(mass, total) for degree, mass in observed.items()} == expected
    print("PASS depth-two alternating Schur sampler against exhaustive weighted matrices")


def interval_binary_balanced(depth):
    """Return certified bounds using the exceptional two-long-factor tail."""
    q = F(1, 2)
    k = (depth + 1)//2
    coefficient = F(7, 32)
    omitted = (1-q**3)/(1-q)**2 * q**(2*k)
    exception = (1-q**2)*(1-q**3)/(1-q)**2 * q**(4*k)
    main = q**depth * coefficient
    return max(F(0), main - q**depth * omitted), main + exception


if __name__ == "__main__":
    check_mark_moments()
    check_good_frames()
    check_depth_two()
    for depth in (8, 12, 16):
        lo, hi = interval_binary_balanced(depth)
        print(f"Binary balanced s={depth}: {float(lo):.12g} <= P(log negativity > 0) <= {float(hi):.12g}")
