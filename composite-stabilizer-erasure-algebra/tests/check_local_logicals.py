"""Independent exact checks of localized stabilizer ambiguity over composite alphabets."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from itertools import combinations, product
from math import gcd, prod
from random import Random
from unittest import TestCase, main


def pairing(left, right, d):
    """Pauli symplectic pairing, storing each site's X/Z coordinates together."""
    return sum(
        left[i] * right[i + 1] - left[i + 1] * right[i]
        for i in range(0, len(left), 2)
    ) % d


def subgroup(generators, d):
    return {
        tuple(sum(coeff * coord for coeff, coord in zip(coefficients, column)) % d
              for column in zip(*generators))
        for coefficients in product(range(d), repeat=len(generators))
    }


def determinant(rows):
    size = len(rows)
    if size == 0:
        return 1
    return sum((-1) ** i * value * determinant(
        [row[:i] + row[i + 1:] for row in rows[1:]]
    ) for i, value in enumerate(rows[0]))


def projected_image_size(generators, coordinates, d):
    """Recover the Smith diagonals from the gcds of all fixed-order minors."""
    previous = 1
    answer = 1
    for k in range(1, min(len(coordinates), len(generators)) + 1):
        determinantal_divisor = 0
        for selected_rows in combinations(coordinates, k):
            for selected_columns in combinations(generators, k):
                minor = [[column[row] for column in selected_columns] for row in selected_rows]
                determinantal_divisor = gcd(determinantal_divisor, determinant(minor))
        if not determinantal_divisor:
            break
        answer *= d // gcd(d, determinantal_divisor // previous)
        previous = determinantal_divisor
    return answer


def localized_dimensions(stabilizer, erased_locals, d):
    normalizer = {p for p in erased_locals if all(pairing(p, s, d) == 0 for s in stabilizer)}
    locally_trivial = len(stabilizer & erased_locals)
    radical = {p for p in normalizer if all(pairing(p, q, d) == 0 for q in normalizer)}
    return len(normalizer) // locally_trivial, len(radical) // locally_trivial


class LocalLogicals(TestCase):
    def test_both_single_erasure_classes_for_exact_ququart_examples(self):
        examples = (
            (((2, 0, 2, 0), (0, 2, 0, 2)), ((4, 4), (4, 4))),
            (((0, 2, 0, 0), (0, 0, 0, 2)), ((4, 1), (4, 1))),
            (((0, 2, 0, 1),), ((8, 2), (2, 2))),
        )
        local_first = {(x, z, 0, 0) for x, z in product(range(4), repeat=2)}
        local_second = {(0, 0, x, z) for x, z in product(range(4), repeat=2)}
        for generators, expected in examples:
            stabilizer = subgroup(generators, 4)
            local_data = tuple(localized_dimensions(stabilizer, local, 4)
                               for local in (local_first, local_second))
            self.assertEqual(local_data, expected)

    def test_smith_and_complement_product_against_pauli_enumeration(self):
        random = Random(20261230)
        for d in (2, 3, 4, 6, 8):
            local_first = {(x, z, 0, 0) for x, z in product(range(d), repeat=2)}
            local_second = {(0, 0, x, z) for x, z in product(range(d), repeat=2)}
            for _ in range(18):
                left = tuple(random.randrange(d) for _ in range(4))
                while True:
                    right = tuple(random.randrange(d) for _ in range(4))
                    if pairing(left, right, d) == 0:
                        break
                generators = (left, right)
                stabilizer = subgroup(generators, d)
                total = projected_image_size(generators, range(4), d)
                first = projected_image_size(generators, (0, 1), d)
                second = projected_image_size(generators, (2, 3), d)
                self.assertEqual(total, len(stabilizer))
                left_size, left_radical = localized_dimensions(stabilizer, local_first, d)
                right_size, right_radical = localized_dimensions(stabilizer, local_second, d)
                self.assertEqual(left_size * total * first, d ** 2 * second)
                self.assertEqual(right_size * total * second, d ** 2 * first)
                self.assertEqual(left_size * right_size, (d ** 2 // total) ** 2)
                self.assertEqual(left_radical, right_radical)
                first_commutator_columns = [
                    tuple(pairing(a[:2], b[:2], d) for a in generators)
                    for b in generators
                ]
                commutator_size = projected_image_size(first_commutator_columns, range(2), d)
                self.assertEqual(left_radical * len(stabilizer & local_first)
                                 * len(stabilizer & local_second) * commutator_size, total)

    def test_weighted_stabilizer_group_keeps_just_parity_on_the_second_site(self):
        # The code |a>|-2a mod 4> has two-dimensional parity sectors.
        codeword_sites = [tuple((a, -2 * a % 4)) for a in range(4)]
        coherent_after_first = {(a, b) for a, b in product(range(4), repeat=2)
                                if codeword_sites[a][0] == codeword_sites[b][0]}
        coherent_after_second = {(a, b) for a, b in product(range(4), repeat=2)
                                 if codeword_sites[a][1] == codeword_sites[b][1]}
        self.assertEqual(coherent_after_first, {(a, a) for a in range(4)})
        self.assertEqual(coherent_after_second,
                         {(a, b) for a, b in product(range(4), repeat=2) if (a - b) % 2 == 0})


if __name__ == "__main__":
    main()
