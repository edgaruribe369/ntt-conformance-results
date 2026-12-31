# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Enumerate exact tripartite stabilizer types via symmetric graph charts."""

from collections import Counter
from fractions import Fraction
from itertools import accumulate, combinations, combinations_with_replacement, product
from math import prod


def rref(rows, width, q):
    rows = [list(row) for row in rows]
    pivots = []
    for col in range(width):
        level = len(pivots)
        index = next((i for i in range(level, len(rows)) if rows[i][col]), None)
        if index is None:
            continue
        rows[level], rows[index] = rows[index], rows[level]
        inv = pow(rows[level][col], -1, q)
        rows[level] = [(inv * value) % q for value in rows[level]]
        for i, row in enumerate(rows):
            if i != level and row[col]:
                factor = row[col]
                rows[i] = [(value - factor * base) % q for value, base in zip(row, rows[level])]
        pivots.append(col)
        if len(pivots) == len(rows):
            break
    return rows[:len(pivots)], pivots


def nullspace(rows, width, q):
    echelon, pivots = rref(rows, width, q)
    basis = []
    for free in sorted(set(range(width)) - set(pivots)):
        vector = [0] * width
        vector[free] = 1
        for row, pivot in zip(echelon, pivots):
            vector[pivot] = -row[free] % q
        basis.append(vector)
    return basis


def subspaces(dimension, q):
    for rank in range(dimension + 1):
        for pivots in combinations(range(dimension), rank):
            free = sorted(set(range(dimension)) - set(pivots))
            cells = [(i, j) for i, pivot in enumerate(pivots) for j in free if j > pivot]
            for coefficients in product(range(q), repeat=len(cells)):
                rows = [[0] * dimension for _ in pivots]
                for i, pivot in enumerate(pivots):
                    rows[i][pivot] = 1
                for (i, j), x in zip(cells, coefficients):
                    rows[i][j] = x
                yield rows, pivots


def lagrangians(n, q):
    """Use each X projection P and symmetric pairing on P exactly once."""
    for space, pivots in subspaces(n, q):
        rank = len(pivots)
        vertical = [[0] * n + row for row in nullspace(space, n, q)]
        cells = list(combinations_with_replacement(range(rank), 2))
        for coefficients in product(range(q), repeat=len(cells)):
            lifts = [[0] * n for _ in pivots]
            for (i, j), value in zip(cells, coefficients):
                lifts[i][pivots[j]] = value
                lifts[j][pivots[i]] = value
            yield [x + z for x, z in zip(space, lifts)] + vertical


def entanglement_type(generators, party_sizes, q):
    n = sum(party_sizes)
    cuts = (0, *accumulate(party_sizes))
    columns = list(zip(*generators))
    parties = [columns[start:stop] + columns[n+start:n+stop]
               for start, stop in zip(cuts, cuts[1:])]
    omitted = [nullspace(party, n, q) for party in parties]
    local = [n - len(rref(parties[(i+1) % 3] + parties[(i+2) % 3], n, q)[1])
             for i in range(3)]
    ghz = n - len(rref(sum(omitted, []), n, q)[1])
    pairs = []
    for i, j, k in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
        residual = len(omitted[k]) - local[i] - local[j] - ghz
        assert residual >= 0 and residual % 2 == 0
        pairs.append(residual // 2)
    assert [local[0] + pairs[0] + pairs[1] + ghz,
            local[1] + pairs[0] + pairs[2] + ghz,
            local[2] + pairs[1] + pairs[2] + ghz] == list(party_sizes)
    return (*local, *pairs, ghz)


def distribution(party_sizes, q):
    n = sum(party_sizes)
    counts = Counter(entanglement_type(rows, party_sizes, q) for rows in lagrangians(n, q))
    assert sum(counts.values()) == prod(q**j + 1 for j in range(1, n + 1))
    # Every nonzero fixed Pauli label belongs to 1/(q**n + 1) of the spaces.
    for party, size in enumerate(party_sizes):
        expected_count = (sum(counts.values()) // (q**n + 1)) * (q**(2*size) - 1)
        assert sum(count * (q**kind[party] - 1) for kind, count in counts.items()) == expected_count
    return counts


def divide(numerator, denominator):
    quotient, remainder = divmod(numerator, denominator)
    assert not remainder
    return quotient


def symplectic_order(n, q):
    return q**(n*n) * prod(q**(2*j) - 1 for j in range(1, n + 1))


def general_linear_order(n, q):
    return prod(q**n - q**j for j in range(n))


def isotropic_count(n, k, q):
    return divide(prod(q**(2*(n-j)) - 1 for j in range(k)),
                  prod(q**j - 1 for j in range(1, k + 1)))


def orbit_count(sizes, kind, q):
    locals_ = kind[:3]
    edge_pairs = kind[3:6]
    ghz = kind[-1]
    residual = [n-local for n, local in zip(sizes, locals_)]
    local_choices = prod(isotropic_count(n, local, q) for n, local in zip(sizes, locals_))
    ghz_radicals = prod(isotropic_count(n, ghz, q) for n in residual)
    # One symplectic decomposition per party and one anti-isometry per edge.
    edge_order = prod(symplectic_order(pairs, q) for pairs in edge_pairs)
    decompositions_and_matchings = divide(
        prod(symplectic_order(n-ghz, q) for n in residual), edge_order
    )
    radical_matchings = general_linear_order(ghz, q)**2
    graph_lifts = q**(2*ghz*sum(edge_pairs))
    transversal_extensions = q**(ghz*(ghz+1)//2)
    return local_choices * ghz_radicals * decompositions_and_matchings * radical_matchings * graph_lifts * transversal_extensions


def compact_count(sizes, kind, q):
    """Use the final product in the paper rather than the extension count."""
    ghz = kind[-1]
    residual = [size - local for size, local in zip(sizes, kind[:3])]
    numerator = prod(isotropic_count(size, local, q) * symplectic_order(n, q)
                     for size, local, n in zip(sizes, kind[:3], residual))
    denominator = general_linear_order(ghz, q)
    denominator *= prod(symplectic_order(pairs, q) for pairs in kind[3:6])
    denominator *= q**(2*ghz*sum(kind[3:6]) + ghz*(ghz+1))
    return divide(numerator, denominator)


def all_types(sizes):
    for ghz in range(min(sizes) + 1):
        for ab, ac, bc in product(*(range(min(sizes[i], sizes[j]) + 1)
                                    for i, j in ((0, 1), (0, 2), (1, 2)))):
            local = (sizes[0]-ghz-ab-ac, sizes[1]-ghz-ab-bc, sizes[2]-ghz-ac-bc)
            if min(local) >= 0:
                yield (*local, ab, ac, bc, ghz)


def independent_distribution_check(sizes, q):
    observed = distribution(sizes, q)
    model = {kind: orbit_count(sizes, kind, q) for kind in all_types(sizes)}
    assert observed == model == {kind: compact_count(sizes, kind, q) for kind in model}
    return observed


def finite_products(q, n, exponent=1, sign=-1):
    return prod(Fraction(1) + sign * Fraction(1, q**(exponent*j)) for j in range(1, n+1))


def check_boundary_identity(sizes, q):
    """Check the normalization that isolates the limiting cascade factors."""
    a, b, c = sizes
    n = sum(sizes)
    offset = a + b - c
    total = prod(q**j + 1 for j in range(1, n+1))
    for kind in all_types(sizes):
        la, lb, lc, eab, eac, ebc, g = kind
        if la or lb:
            continue
        exponent = lc * (offset+lc) + g*(g-1)//2
        probability = Fraction(1, q**exponent)
        probability *= prod(finite_products(q, size, exponent=2) for size in sizes)
        probability /= prod(finite_products(q, edge, exponent=2) for edge in (eab, eac, ebc))
        probability /= finite_products(q, lc)
        probability /= finite_products(q, g)
        probability /= finite_products(q, n, sign=1)
        assert probability == Fraction(orbit_count(sizes, kind, q), total), (sizes, q, kind)
        lower = finite_products(q, a, exponent=2) / finite_products(q, eac, exponent=2)
        lower *= finite_products(q, b, exponent=2) / finite_products(q, ebc, exponent=2)
        margin = 2 * min(a, b) - offset - lc - g
        assert margin >= 0 and lower >= 1 - Fraction(1, q**margin)


def check_ratios_and_totals():
    cases = ((2, 2, 2), (4, 4, 4), (6, 4, 4), (4, 4, 8), (4, 4, 9), (2, 0, 1))
    for q, sizes in product((2, 3, 5), cases):
        types = {kind: compact_count(sizes, kind, q) for kind in all_types(sizes)}
        assert sum(types.values()) == prod(q**j + 1 for j in range(1, sum(sizes)+1))
        for kind, count in types.items():
            local, pairs, ghz = kind[:3], kind[3:6], kind[-1]
            if min(pairs) == 0:
                continue
            successor = (*local, *(edge-1 for edge in pairs), ghz+2)
            ratio = Fraction(q*q, (q**(ghz+1)-1)*(q**(ghz+2)-1))
            ratio *= prod(1-Fraction(1, q**(2*edge)) for edge in pairs)
            assert ratio == Fraction(types[successor], count)
        if q == 2 and sizes in ((2, 2, 2), (4, 4, 4)):
            no_local = {kind[-1]: count for kind, count in types.items() if not any(kind[:3])}
            if sizes == (2, 2, 2):
                assert Fraction(no_local[2], sum(no_local.values())) == Fraction(9, 25)
            else:
                assert max(no_local, key=no_local.get) == 2


def check_alternating_nullities():
    for q, h in ((2, 0), (2, 4), (3, 3), (3, 4)):
        cells = list(combinations(range(h), 2))
        counts = Counter()
        for coefficients in product(range(q), repeat=len(cells)):
            matrix = [[0]*h for _ in range(h)]
            for (i, j), value in zip(cells, coefficients):
                matrix[i][j], matrix[j][i] = value, -value % q
            counts[h-len(rref(matrix, h, q)[1])] += 1
        total = q**len(cells)
        for g in range(h % 2, h+1, 2):
            expected = finite_products(q, h) * Fraction(1, q**(g*(g-1)//2))
            expected /= finite_products(q, g) * finite_products(q, (h-g)//2, exponent=2)
            assert expected == Fraction(counts[g], total)
        assert all((h-g) % 2 == 0 for g in counts)


if __name__ == "__main__":
    for q, sizes in ((2, (1, 1, 1)), (3, (1, 1, 1)), (2, (2, 1, 1)), (3, (2, 1, 1))):
        result = independent_distribution_check(sizes, q)
        print(q, sizes, sorted(result.items()), flush=True)
    for q in (2, 3, 5):
        for sizes in ((4, 4, 6), (4, 4, 8), (4, 4, 9), (5, 3, 6)):
            check_boundary_identity(sizes, q)
    check_ratios_and_totals()
    check_alternating_nullities()
    print("PASS exact type counts, GHZ ratios, alternating forms, and boundary factors")
