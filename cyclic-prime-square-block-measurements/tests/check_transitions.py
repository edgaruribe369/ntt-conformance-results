# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Independent enumeration of cyclic p-squared measurement transitions."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product


def pairing(left, right, sites):
    """Integer symplectic pairing in shift-then-phase coordinates."""
    return sum(left[i] * right[sites + i] - left[sites + i] * right[i]
               for i in range(sites))


def p_power_exponent(cardinality, p):
    """Return the exact logarithm of a positive p-power cardinality."""
    exponent = 0
    while cardinality > 1:
        cardinality, remainder = divmod(cardinality, p)
        assert remainder == 0
        exponent += 1
    return exponent


def theoretical_joint(p, sites, defect):
    """The proposed law indexed by (intersection exponent, output defect)."""
    free = sites - defect
    n_vectors = p**(2 * sites) - 1
    n_local = p**free - 1
    reciprocal = Fraction(1, p**free)
    outcomes = {
        (0, defect): Fraction(p**(2 * sites) - p**(2 * sites - free), n_vectors),
        (1, defect - 1): Fraction(p**(2 * sites - free) - p**free, n_vectors),
        (1, defect): Fraction(n_local, n_vectors) * (1 - Fraction(1, p)),
        (1, defect + 1): Fraction(n_local, n_vectors) * (Fraction(1, p) - reciprocal),
        (2, defect): (1 - reciprocal) / n_vectors,
    }
    assert sum(outcomes.values()) == 1
    assert all(probability >= 0 for probability in outcomes.values())
    return {outcome: probability for outcome, probability in outcomes.items() if probability}


def standard_module(p, sites, defect):
    """Enumerate a self-dual module with the specified number of p-planes."""
    modulus = p*p
    free = sites - defect
    shifts = [(0,)] * free + [range(0, modulus, p)] * defect
    phases = [range(modulus)] * free + [range(0, modulus, p)] * defect
    return frozenset(product(*shifts, *phases))


def check_primitive_directions(p, sites, defect):
    """Enumerate every primitive w and count p(K/H) from pK and H."""
    modulus = p*p
    free = sites - defect
    labels = standard_module(p, sites, defect)
    kernels = {}
    counts = Counter()
    for w in product(range(modulus), repeat=2 * sites):
        if all(value % p == 0 for value in w):
            continue
        # These coordinates determine the full pairing functional on L.
        restriction = (w[:free]
                       + tuple(value % p for value in w[free:sites])
                       + tuple(value % p for value in w[sites + free:]))
        if restriction not in kernels:
            kernel = {v for v in labels if pairing(v, w, sites) % modulus == 0}
            kernels[restriction] = (len(kernel),
                                    {tuple(p*x % modulus for x in v) for v in kernel})
        kernel_size, p_kernel = kernels[restriction]
        line = {tuple(a*x % modulus for x in w) for a in range(modulus)}
        intersection = line & labels
        assert kernel_size // len(intersection) == modulus**(sites - 1)
        r = p_power_exponent(len(intersection), p)
        image_size = len(p_kernel) // len(p_kernel & intersection)
        defect_out = sites - 1 - p_power_exponent(image_size, p)
        counts[r, defect_out] += 1
    total = modulus**(2 * sites) - p**(2 * sites)
    assert sum(counts.values()) == total
    actual = {key: Fraction(count, total) for key, count in counts.items()}
    assert actual == theoretical_joint(p, sites, defect), (p, sites, defect, actual)
    return total


def binary_residue_lagrangians(sites):
    """Generate field Lagrangians by enumerating reduced row echelon forms."""
    positions = range(2 * sites)
    for pivots in combinations(positions, sites):
        free = tuple(i for i in positions if i not in pivots)
        variables = tuple((r, c) for r, pivot in enumerate(pivots)
                          for c in free if c > pivot)
        for entries in product((0, 1), repeat=len(variables)):
            basis = [[int(column == pivot) for column in positions] for pivot in pivots]
            for (row, column), entry in zip(variables, entries):
                basis[row][column] = entry
            if all(pairing(a, b, sites) % 2 == 0 for a, b in combinations(basis, 2)):
                yield basis, free


def ququart_free_modules(sites):
    """Lift an identity pivot minor and test exact modular isotropy."""
    for residue, free in binary_residue_lagrangians(sites):
        variables = tuple((r, c) for r in range(sites) for c in free)
        for entries in product((0, 2), repeat=len(variables)):
            basis = [row.copy() for row in residue]
            for (row, column), entry in zip(variables, entries):
                basis[row][column] += entry
            if any(pairing(a, b, sites) % 4 != 0 for a, b in combinations(basis, 2)):
                continue
            columns = tuple(zip(*basis))
            yield frozenset(
                tuple(sum(x*y for x, y in zip(vector, column)) % 4 for column in columns)
                for vector in product(range(4), repeat=sites)
            )


def measure_last(labels, sites):
    """Project commuting labels onto the unmeasured sites."""
    remaining = frozenset(v[:sites - 1] + v[sites:-1]
                          for v in labels if v[sites - 1] == 0)
    assert len(remaining) == 4**(sites - 1)
    size = len({v[sites - 1] for v in labels})
    r = 2 - p_power_exponent(size, 2)
    reduced = {tuple(c % 2 for c in v) for v in remaining}
    defect = sites - 1 - p_power_exponent(len(reduced), 2)
    return remaining, r, defect


def check_block_labels(labels, p, sites, kept):
    """Count a joint outcome image and residual module by direct projection."""
    measured_shifts = {v[kept:sites] for v in labels}
    output = {v[:kept] + v[sites:sites + kept]
              for v in labels if not any(v[kept:sites])}
    assert len(output) == p**(2 * kept)
    reduced = {tuple(x % p for x in v) for v in output}
    defect = kept - p_power_exponent(len(reduced), p)
    return defect, len(measured_shifts)


def overlap_law(p, sites, kept):
    """Multiply the proposed elementary Bernoulli generating factors."""
    law = {0: Fraction(1)}
    for j in range(kept + 1, sites + 1):
        chance = Fraction(1, 1 + p**j)
        updated = Counter()
        for ell, mass in law.items():
            updated[ell] += mass * (1 - chance)
            updated[ell + 1] += mass * chance
        law = updated
    return law


def field_rank(rows, p):
    """Rank by modular elimination of nonzero pivots."""
    basis = {}
    for row in rows:
        row = list(row)
        for j in range(len(row)):
            entry = row[j]
            if not entry:
                continue
            if j in basis:
                row = [(x - entry*y) % p for x, y in zip(row, basis[j])]
            else:
                basis[j] = tuple(x * pow(entry, -1, p) % p for x in row)
                break
    return len(basis)


def block_matrix_oracle(p, sites, kept, ell):
    """Evaluate the conditional block prediction by literal matrix counts."""
    positions = tuple((i, j) for i in range(ell) for j in range(i, ell))
    counts = Counter()
    for entries in product(range(p), repeat=len(positions)):
        symmetric = [[0] * ell for _ in range(ell)]
        for (i, j), value in zip(positions, entries):
            symmetric[i][j] = symmetric[j][i] = value
        rank = field_rank(symmetric, p)
        nullity = ell - rank
        for entries_b in product(range(p), repeat=ell * kept):
            rows = [row + list(entries_b[kept*i:kept*(i + 1)])
                    for i, row in enumerate(symmetric)]
            defect = field_rank(rows, p) - rank
            outcomes = p**(2 * (sites - kept) - ell - nullity + defect)
            counts[defect, outcomes] += 1
    total = sum(counts.values())
    return {key: Fraction(count, total) for key, count in counts.items()}


def canonical_residue_lifts(p, sites, kept, ell):
    """Enumerate a full lift fiber with residue overlap ell.

    First use the horizontal graph, then rotate ell measured coordinates
    by the symplectic Fourier map so that they become pure phase axes.
    """
    modulus = p*p
    positions = tuple((i, j) for i in range(sites) for j in range(i, sites))
    rotated_from = sites - ell
    assert rotated_from >= kept
    for entries in product(range(0, modulus, p), repeat=len(positions)):
        symmetric = [[0] * sites for _ in range(sites)]
        for (i, j), value in zip(positions, entries):
            symmetric[i][j] = symmetric[j][i] = value
        labels = set()
        for x in product(range(modulus), repeat=sites):
            z = tuple(sum(value*coordinate for value, coordinate in zip(row, x)) % modulus
                      for row in symmetric)
            labels.add(x[:rotated_from] + tuple(-u % modulus for u in z[rotated_from:])
                       + z[:rotated_from] + x[rotated_from:])
        yield labels


def check_canonical_block_fibers():
    """Check larger or odd-prime cases conditional on every residue overlap."""
    for p, sites, kept in ((2, 4, 2), (3, 3, 1)):
        for ell in range(sites - kept + 1):
            counts = Counter(check_block_labels(labels, p, sites, kept)
                             for labels in canonical_residue_lifts(p, sites, kept, ell))
            assert sum(counts.values()) == p**(sites * (sites + 1) // 2)
            actual = {key: Fraction(count, sum(counts.values()))
                      for key, count in counts.items()}
            assert actual == block_matrix_oracle(p, sites, kept, ell), (
                p, sites, kept, ell, actual
            )
        print(f"All {p=}, {sites=}, {kept=} canonical block fibers pass")


def check_two_physical_measurements():
    """Test the path law and simultaneous-support identity by direct lifts."""
    paths = Counter()
    final_defects = Counter()
    block_counts = Counter()
    for labels in ququart_free_modules(3):
        after_one, r1, k1 = measure_last(labels, 3)
        after_two, r2, k2 = measure_last(after_one, 2)
        simultaneous = {v[:1] + v[3:4] for v in labels if v[1] == v[2] == 0}
        measured_image = {(v[1], v[2]) for v in labels}
        assert simultaneous == after_two
        assert len(measured_image) == 2**(4 - r1 - r2)
        overlap = {tuple(c % 2 for c in v) for v in labels
                   if all(v[i] % 2 == 0 for i in (0, 1, 2, 3))}
        ell = p_power_exponent(len(overlap), 2)
        block_counts[ell, k2, len(measured_image)] += 1
        paths[r1, k1, r2, k2] += 1
        final_defects[k2] += 1
    assert sum(paths.values()) == 8640
    expected = {(r1, k1, r2, k2): a * b
                for (r1, k1), a in theoretical_joint(2, 3, 0).items()
                for (r2, k2), b in theoretical_joint(2, 2, k1).items()}
    actual = {path: Fraction(count, 8640) for path, count in paths.items()}
    assert actual == expected
    assert final_defects == {0: 8010, 1: 630}
    assert Fraction(final_defects[1], 8640) == Fraction(7, 96)
    expected_block = {(ell, defect, outcomes): a * b
                      for ell, a in overlap_law(2, 3, 1).items()
                      for (defect, outcomes), b in block_matrix_oracle(2, 3, 1, ell).items()}
    assert {key: Fraction(count, 8640) for key, count in block_counts.items()} == expected_block
    print("8640 three-ququart free modules: two-step joint law passes")
    print("Block (residue overlap, defect, support) counts:", sorted(block_counts.items()))
    print("Final defect counts:", sorted(final_defects.items()))


if __name__ == "__main__":
    n_directions = 0
    n_orbits = 0
    for prime, maximum_sites in ((2, 4), (3, 2), (5, 1)):
        for sites in range(1, maximum_sites + 1):
            for defect in range(sites + 1):
                n_directions += check_primitive_directions(prime, sites, defect)
                n_orbits += 1
    print(f"{n_directions} primitive directions across {n_orbits} module orbits pass")
    check_two_physical_measurements()
    check_canonical_block_fibers()
