# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Enumerate the three-ququart input orbit and check two-ququart outputs."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product


def pairing(left, right, n, d):
    """Evaluate the symplectic form on shift and phase coordinates."""
    return sum(left[k] * right[n + k] - left[n + k] * right[k]
               for k in range(n)) % d


def module_span(basis, d):
    """Return the label span of a modular basis."""
    return frozenset(
        tuple(sum(c * x for c, x in zip(coefficients, coordinates)) % d
              for coordinates in zip(*basis))
        for coefficients in product(range(d), repeat=len(basis))
    )


def field_lagrangians(n):
    """Generate a canonical basis of every binary Lagrangian by direct search."""
    candidates = tuple(v for v in product(range(2), repeat=2 * n) if any(v))
    visited = set()
    for basis in combinations(candidates, n):
        if any(pairing(x, y, n, 2) for x, y in combinations(basis, 2)):
            continue
        space = module_span(basis, 2)
        if len(space) == 2**n and space not in visited:
            visited.add(space)
            yield basis


def lift_frame(basis, n, d):
    """Construct a symplectic frame lifting the prescribed binary basis."""
    binary_labels = tuple(product(range(2), repeat=2 * n))
    partners = []
    for index in range(n):
        partner = next(v for v in binary_labels
                       if all(pairing(x, v, n, 2) == (i == index)
                              for i, x in enumerate(basis))
                       and all(pairing(y, v, n, 2) == 0 for y in partners))
        partners.append(partner)
    left = list(basis)
    right = partners
    for i in range(n):
        e, f = left[i], right[i]
        unit_inverse = pow(pairing(e, f, n, d), -1, d)
        f = tuple(unit_inverse * x % d for x in f)
        right[i] = f
        for vectors in (left, right):
            for k in range(i + 1, n):
                v = vectors[k]
                e_coefficient = pairing(v, f, n, d)
                f_coefficient = pairing(e, v, n, d)
                vectors[k] = tuple((x - e_coefficient * y - f_coefficient * z) % d
                                   for x, y, z in zip(v, e, f))
    return left, right


def ququart_label_modules(n):
    """Enumerate all lifts in symmetric graph coordinates over each residue."""
    positions = tuple((i, j) for i in range(n) for j in range(i, n))
    for binary in field_lagrangians(n):
        left, right = lift_frame(binary, n, 4)
        for values in product((0, 2), repeat=len(positions)):
            graph = [[0] * n for _ in range(n)]
            for (i, j), entry in zip(positions, values):
                graph[i][j] = graph[j][i] = entry
            basis = tuple(
                tuple((y + sum(graph[i][j] * z for j, z in enumerate(column))) % 4
                      for y, column in zip(left[i], zip(*right)))
                for i in range(n)
            )
            yield module_span(basis, 4)


def check_three_ququarts():
    multiplicities = {False: Counter(), True: Counter()}
    ranks = {False: Counter(), True: Counter()}
    joint_support = Counter()
    parents = set()
    for labels in ququart_label_modules(3):
        assert labels not in parents and len(labels) == 64
        parents.add(labels)
        commuting_labels = tuple(v for v in labels if v[2] == 0)
        output = frozenset((x_a, x_b, z_a, z_b)
                           for x_a, x_b, _, z_a, z_b, _ in commuting_labels)
        assert len(output) == 16

        # The primitive helper Z commutes with precisely the zero-shift labels.
        # The image size of the helper shift character is the outcome support.
        helper_support = len(labels) // len(commuting_labels)
        assert helper_support == len({v[2] for v in labels})

        # In both output types, all nonzero p-torsion labels have even entries.
        # The doubling image has size 4 for the free type and size 2 otherwise.
        doubling_image = {tuple(2 * x % 4 for x in v) for v in output}
        assert len(doubling_image) in (2, 4)
        nonfree = len(doubling_image) == 2
        torsion_intersection = sum(all(x % 2 == 0 for x in v) for v in output)
        assert torsion_intersection == 4 * (1 + nonfree)
        readout_support = 16 // torsion_intersection
        assert readout_support == (2 if nonfree else 4)

        local_size = sum(x_b == z_b == 0 for _, x_b, _, z_b in output)
        assert local_size in (1, 2, 4)
        rank = 4 // local_size
        ranks[nonfree][rank] += 1
        multiplicities[nonfree][output] += 1
        joint_support[helper_support, nonfree] += 1

    assert len(parents) == 8640
    assert joint_support == {(1, False): 120, (2, False): 480,
                             (2, True): 360, (4, False): 7680}
    assert len(multiplicities[False]) == 120
    assert len(multiplicities[True]) == 30
    assert set(multiplicities[False].values()) == {69}
    assert set(multiplicities[True].values()) == {12}
    assert ranks[False] == {1: 2484, 2: 2484, 4: 3312}
    assert ranks[True] == {1: 144, 2: 216}

    tot_free, tot_nonfree = (sum(ranks[t].values()) for t in (False, True))
    assert Fraction(tot_nonfree, tot_free + tot_nonfree) == Fraction(1, 24)
    partial_purity = {t: sum(Fraction(count, rank)
                             for rank, count in histogram.items())
                      for t, histogram in ranks.items()}
    assert partial_purity[False] / tot_free == Fraction(11, 20)
    assert partial_purity[True] / tot_nonfree == Fraction(7, 10)
    assert sum(partial_purity.values()) / len(parents) == Fraction(89, 160)
    print("PASS 8640 three-ququart modules, output ranks, torsion, and mean purity")


if __name__ == "__main__":
    check_three_ququarts()
