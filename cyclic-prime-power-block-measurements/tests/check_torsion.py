# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check cyclic prime-power block measurement torsion by exact enumeration."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import prod
from random import Random


def matvec(matrix, vector, modulus):
    return tuple(sum(x * y for x, y in zip(row, vector)) % modulus for row in matrix)


def transpose(matrix, columns):
    return tuple(tuple(row[column] for row in matrix) for column in range(columns))


def symmetric_matrices(size, modulus):
    positions = tuple((i, j) for i in range(size) for j in range(i, size))
    for entries in product(range(modulus), repeat=len(positions)):
        matrix = [[0] * size for _ in range(size)]
        for (i, j), entry in zip(positions, entries):
            matrix[i][j] = matrix[j][i] = entry
        yield tuple(map(tuple, matrix))


def rectangular_matrices(rows, columns, modulus):
    for entries in product(range(modulus), repeat=rows * columns):
        yield tuple(entries[i * columns:(i + 1) * columns] for i in range(rows))


def proposed_invariants(a, b, p, depth, measured, kept):
    """Compute the predicted kernel cardinalities of the layered matrices."""
    ell = len(a)
    small = p**(depth - 1)
    bt = transpose(b, kept)
    map_kernel = sum(not any(matvec(a, u, small)) and not any(matvec(bt, u, small))
                     for u in product(range(small), repeat=ell))
    layer_sizes = []
    for j in range(depth):
        scale_right, scale_lower = p**(depth - j), p**j
        top = tuple(tuple(row_a) + tuple(scale_right * e for e in row_b)
                    for row_a, row_b in zip(a, b))
        bottom = tuple(tuple(scale_lower * e for e in row) + (0,) * kept for row in bt)
        cardinality = sum(not any(matvec(top + bottom, v, small))
                          for v in product(range(small), repeat=ell + kept))
        divisor = p**((depth - 1 - j) * kept) * map_kernel
        assert cardinality % divisor == 0
        layer_sizes.append(cardinality // divisor)
    layer_sizes.append(p**(depth * kept))
    return tuple(layer_sizes), p**(depth * measured - ell) // map_kernel


def pairing(left, right, sites, modulus):
    return sum(left[i] * right[sites + i] - left[sites + i] * right[i]
               for i in range(sites)) % modulus


def direct_projection(basis, p, depth, kept, with_record=False):
    """Generate the full stabilizer module and count actual measured shifts."""
    sites = len(basis)
    ring = p**depth
    columns = tuple(zip(*basis))
    supported = set()
    survivors = set()
    record_subgroup = set()
    for coefficients in product(range(ring), repeat=sites):
        label = matvec(columns, coefficients, ring)
        measured_shifts = label[kept:sites]
        supported.add(measured_shifts)
        if not any(measured_shifts):
            survivor = label[:kept] + label[sites:sites + kept]
            survivors.add(survivor)
            if with_record and not any(survivor):
                record_subgroup.add(label[sites + kept:])
    assert len(survivors) == ring**kept
    torsion = tuple(sum(all(coordinate % p**(depth - j) == 0 for coordinate in label)
                        for label in survivors)
                    for j in range(depth + 1))
    if with_record:
        assert len(supported) * len(record_subgroup) == ring**(sites - kept)
        return torsion, len(supported), cyclic_lengths(record_subgroup, p, depth)
    return torsion, len(supported)


def power_exponent(power, p):
    exponent = 0
    while power > 1:
        power, remainder = divmod(power, p)
        assert remainder == 0
        exponent += 1
    return exponent


def cyclic_lengths(module, p, depth):
    """Recover cyclic lengths from the order filtration."""
    order_logs = [
        power_exponent(sum(all(value % p**(depth - j) == 0 for value in row)
                           for row in module), p)
        for j in range(depth + 1)
    ]
    at_least = [order_logs[j + 1] - order_logs[j] for j in range(depth)] + [0]
    return tuple(length for length in range(depth, 0, -1)
                 for _ in range(at_least[length - 1] - at_least[length]))


def survivor_depths(torsion, p, depth, kept):
    lower = [power_exponent(torsion[j], p) - j * kept
             for j in range(depth // 2 + 1)]
    at_least = [y - x for x, y in zip(lower, lower[1:])] + [0]
    result = tuple(j for j in range(depth // 2, 0, -1)
                   for _ in range(at_least[j - 1] - at_least[j]))
    assert len(result) <= kept
    assert all(power_exponent(torsion[j], p)
               == j * kept + sum(min(j, depth - j, t) for t in result)
               for j in range(depth + 1))
    return result


def physical_chart(a, b, p, depth, measured, kept, rng):
    """Construct basis rows in physical coordinates, keeping nuisance blocks."""
    ell = len(a)
    sites = kept + measured
    ring = p**depth
    matrix = [[0] * sites for _ in range(sites)]
    for i in range(sites):
        for j in range(i, sites):
            matrix[i][j] = matrix[j][i] = rng.randrange(p**(depth - 1))
    common = sites - ell
    for i in range(ell):
        for j in range(ell):
            matrix[common + i][common + j] = a[i][j]
        for j in range(kept):
            matrix[common + i][j] = matrix[j][common + i] = b[i][j]
    basis = []
    for row in range(sites):
        shift = [int(row == col) for col in range(sites)]
        phase = [p * entry for entry in matrix[row]]
        for j in range(common, sites):
            shift[j], phase[j] = -phase[j] % ring, shift[j]
        basis.append(tuple(shift + phase))
    assert all(pairing(x, y, sites, ring) == 0 for x, y in combinations(basis, 2))
    return tuple(basis)


def check_chart_fibers():
    rng = Random(20261231)
    checked = 0
    for p, depth, measured, kept, ell in [
        (2, 2, 2, 1, 2), (2, 3, 2, 1, 2), (2, 3, 2, 1, 1),
        (3, 2, 2, 1, 2), (3, 3, 1, 1, 1), (2, 4, 2, 1, 2),
        (2, 3, 2, 2, 2), (3, 3, 2, 1, 2), (2, 4, 2, 1, 0),
    ]:
        modulus = p**(depth - 1)
        exponent = ell * (ell + 1) // 2 + ell * kept
        if modulus**exponent <= 1024:
            cases = product(symmetric_matrices(ell, modulus),
                            rectangular_matrices(ell, kept, modulus))
        else:
            def draw_symmetric():
                rows = [[0] * ell for _ in range(ell)]
                for i in range(ell):
                    for j in range(i, ell):
                        rows[i][j] = rows[j][i] = rng.randrange(modulus)
                return tuple(map(tuple, rows))
            cases = [(draw_symmetric(),
                      tuple(tuple(rng.randrange(modulus) for _ in range(kept))
                            for _ in range(ell)))
                     for _ in range(32)]
        for a, b in cases:
            basis = physical_chart(a, b, p, depth, measured, kept, rng)
            actual = direct_projection(basis, p, depth, kept)
            assert actual == proposed_invariants(a, b, p, depth, measured, kept)
            survivor = survivor_depths(actual[0], p, depth, kept)
            deficit = depth * measured - power_exponent(actual[1], p)
            assert len(survivor) <= min(kept, ell)
            assert sum(survivor) <= min(deficit, depth * measured - deficit)
            checked += 1
    print(f"{checked} adapted chart cases pass, including full binary octit block fiber")


def residue_bases(p, sites):
    """Generate residue Lagrangians by reduced row echelon pivots."""
    columns = range(2 * sites)
    for pivots in combinations(columns, sites):
        free = tuple(j for j in columns if j not in pivots)
        variables = tuple((i, j) for i, pivot in enumerate(pivots)
                          for j in free if j > pivot)
        for values in product(range(p), repeat=len(variables)):
            basis = [[int(j == pivot) for j in columns] for pivot in pivots]
            for (i, j), value in zip(variables, values):
                basis[i][j] = value
            if all(pairing(x, y, sites, p) == 0 for x, y in combinations(basis, 2)):
                yield basis, free


def full_two_site_distribution(p, depth):
    """Use all lifts of every reduced echelon basis without a chart."""
    modulus = p**depth
    counts = Counter()
    for residue, free in residue_bases(p, 2):
        for values in product(range(0, modulus, p), repeat=2 * len(free)):
            basis = [row.copy() for row in residue]
            for (i, j), value in zip(product(range(2), free), values):
                basis[i][j] += value
            if pairing(*basis, 2, modulus) == 0:
                counts[direct_projection(basis, p, depth, 1)] += 1
    total = (p + 1) * (p**2 + 1) * p**(3 * (depth - 1))
    assert sum(counts.values()) == total
    return counts


def chart_two_site_distribution(p, depth):
    result = Counter()
    for ell in (0, 1):
        modulus = p**(depth - 1)
        conditional_counts = Counter(
            proposed_invariants(a, b, p, depth, 1, 1)
            for a in symmetric_matrices(ell, modulus)
            for b in rectangular_matrices(ell, 1, modulus)
        )
        field_weight = Fraction(p**(2 * (1 - ell)), 1 + p**2)
        for key, count in conditional_counts.items():
            result[key] += field_weight * Fraction(count, sum(conditional_counts.values()))
    return result


def check_global_laws():
    for p, depth in ((2, 2), (2, 3), (2, 4), (3, 2)):
        direct = full_two_site_distribution(p, depth)
        fraction = {key: Fraction(count, sum(direct.values()))
                    for key, count in direct.items()}
        assert fraction == chart_two_site_distribution(p, depth)
        print(f"p={p}, s={depth}, {sum(direct.values())} full two-site lifts pass")
        if p == 2 and depth == 4:
            assert {key: val for key, val in direct.items() if key[0][2] == 16} == {
                ((1, 4, 16, 16, 16), 4): 48
            }


@cache
def stack_full_rank_probability(p, kept, block):
    total = successes = 0
    nonzero = list(product(range(p), repeat=block))[1:]
    for a, b in product(symmetric_matrices(block, p), rectangular_matrices(kept, block, p)):
        total += 1
        successes += all(any(matvec(a + b, v, p)) for v in nonzero)
    return Fraction(successes, total)


def prob_fixed_record_subgroup(p, depth, measured, kept, lengths):
    sites = measured + kept
    positive = len(lengths)
    factors = Counter(lengths)
    pi_ratio = prod(Fraction(p**j, p**j + 1)
                    for j in range(kept + 1, sites - positive + 1))
    length_factor = prod(
        Fraction(1, (p**(sites - i) + 1) * p**((sites - i) * (length - 1)))
        for i, length in enumerate(lengths)
    )
    rank_factor = prod(stack_full_rank_probability(p, kept, factors[v])
                       for v in range(1, depth))
    return pi_ratio * length_factor * rank_factor


def list_small_record_subgroups(p, depth, measured):
    ring = p**depth
    vectors = tuple(product(range(ring), repeat=measured))
    groups = set()
    for basis in combinations_with_replacement(vectors, measured):
        columns = tuple(zip(*basis))
        groups.add(frozenset(matvec(columns, v, ring)
                             for v in product(range(ring), repeat=measured)))
    return groups


def overlap_distribution(p, measured, kept):
    counts = {0: Fraction(1)}
    for j in range(kept + 1, kept + measured + 1):
        updated = Counter()
        for ell, weight in counts.items():
            updated[ell] += weight * Fraction(p**j, p**j + 1)
            updated[ell + 1] += weight * Fraction(1, p**j + 1)
        counts = updated
    return counts


def check_record_law():
    p, depth, measured, kept = 2, 3, 2, 1
    observed = Counter()
    rng = Random(12317)
    for ell, mass in overlap_distribution(p, measured, kept).items():
        aux = p**(depth - 1)
        weight = mass / aux**(ell * (ell + 1) // 2 + ell * kept)
        for a, b in product(symmetric_matrices(ell, aux), rectangular_matrices(ell, kept, aux)):
            basis = physical_chart(a, b, p, depth, measured, kept, rng)
            torsion, support, lengths = direct_projection(basis, p, depth, kept, True)
            assert (torsion, support) == proposed_invariants(a, b, p, depth, measured, kept)
            observed[lengths] += weight
    subgroups = list_small_record_subgroups(p, depth, measured)
    assert len(subgroups) == 37
    theoretical = Counter()
    for subgroup in subgroups:
        lengths = cyclic_lengths(subgroup, p, depth)
        theoretical[lengths] += prob_fixed_record_subgroup(p, depth, measured, kept, lengths)
    assert observed == theoretical and sum(observed.values()) == 1
    for j in range(1, depth + 1):
        expected = 1 + Fraction(p**measured - 1, p**(measured + kept) + 1) * sum(
            Fraction(1, p**(kept * k)) for k in range(j)
        )
        assert sum(weight * p**sum(min(j, length) for length in lengths)
                   for lengths, weight in observed.items()) == expected
    print(f"Two-octit measured block: record subgroup laws agree over {len(subgroups)} subgroups")
    print(sorted(observed.items()))


def check_equal_record_example():
    p, depth, measured, kept = 2, 4, 2, 1
    a = ((4, 0), (0, 4))
    rng = Random(812)
    for vector, expected in ((((1,), (0,)), (1,)), (((1,), (1,)), (2,))):
        basis = physical_chart(a, vector, p, depth, measured, kept, rng)
        torsion, support, lengths = direct_projection(basis, p, depth, kept, True)
        assert lengths == (3, 1)
        assert support == 16
        assert survivor_depths(torsion, p, depth, kept) == expected
    print("Equal record subgroup type (3,1) gives distinct survivor depths 1 and 2")


def check_depth_coupling_boundary():
    # Integral lift has c=2 and saturated-graph exponent two:
    # A^{-1} B = (0, 1/4)^T, so the limiting shear is zero.
    a = ((4, 4), (4, 0))
    b = ((1,), (0,))
    rng = Random(984)
    for depth, expected_depth in ((3, 1), (4, 2), (5, 2)):
        basis = physical_chart(a, b, 2, depth, 2, 1, rng)
        torsion, support, lengths = direct_projection(basis, 2, depth, 1, True)
        assert survivor_depths(torsion, 2, depth, 1) == (expected_depth,)
        assert sum(lengths) == 4
        assert support == 2**(2*depth - 4)
    print("PASS depth coupling at the sharp boundary s=2c")


if __name__ == "__main__":
    check_chart_fibers()
    check_global_laws()
    check_record_law()
    check_equal_record_example()
    check_depth_coupling_boundary()
