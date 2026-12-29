#!/usr/bin/env python3
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact two-qubit Pauli checks for coupled product-Pfaffian crossings."""

import argparse
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
import unittest


# Two-bit Pauli digits are I, X, Y, Z. The table gives powers of i.
PHASE = ((0, 0, 0, 0), (0, 0, 1, 3), (0, 3, 0, 1), (0, 1, 3, 0))


@cache
def bracket(left, right):
    """Coefficient and label of -i[P_left,P_right]/2 for two qubits."""
    phase = PHASE[left & 3][right & 3] + PHASE[left >> 2][right >> 2]
    coefficient = (0, 1, 0, -1)[phase % 4]
    return coefficient, left ^ right


def nonzero(polynomial):
    return {term: value for term, value in polynomial.items() if value}


@cache
def pfaffian(scores):
    """Integer coefficients, keyed by sorted tuples of draw labels."""
    if not scores:
        return {(): 1}
    result = Counter()
    for j, second in enumerate(scores[1:], start=1):
        edge_sign, label = bracket(scores[0], second)
        if edge_sign:
            sign = edge_sign * (-1) ** (j + 1)
            for term, coefficient in pfaffian(scores[1:j] + scores[j + 1:]).items():
                result[tuple(sorted(term + (label,)))] += sign * coefficient
    return nonzero(result)


def skew_adjugate(scores):
    """Return the polynomial skew matrix Pf(K) K^-1, via Pfaffian minors."""
    count = len(scores)
    result = [[{} for _ in scores] for _ in scores]
    for i, j in combinations(range(count), 2):
        complement = tuple(score for index, score in enumerate(scores) if index not in (i, j))
        sign = (-1) ** (i + j)
        result[i][j] = {term: sign * value for term, value in pfaffian(complement).items()}
        result[j][i] = {term: -value for term, value in result[i][j].items()}
    return result


def coupled_numerator(scores, adjugate):
    """Return omitted labels and the polynomial matrix (Pf(K) K^-1)L."""
    omitted = tuple(label for label in range(1, 16) if label not in scores)
    result = []
    for row in adjugate:
        product_row = []
        for omitted_label in omitted:
            entry = Counter()
            for scored_label, polynomial in zip(scores, row):
                sign, label = bracket(scored_label, omitted_label)
                if sign:
                    for term, value in polynomial.items():
                        entry[tuple(sorted(term + (label,)))] += sign * value
            product_row.append(nonzero(entry))
        result.append(product_row)
    return omitted, result


def rotated_product(polynomial):
    """Find the labels a,b,c in lambda*g_a*(g_b^2 - g_c^2)."""
    active = sorted({label for term in polynomial for label in term})
    if len(active) != 3:
        raise ValueError("expected exactly three active draw labels")
    for a in active:
        b, c = (label for label in active if label != a)
        square_b = tuple(sorted((a, b, b)))
        square_c = tuple(sorted((a, c, c)))
        coefficient = polynomial.get(square_b, 0)
        if coefficient and polynomial == {square_b: coefficient, square_c: -coefficient}:
            return a, b, c, coefficient
    raise ValueError(f"not a rotated product: {polynomial}")


def rotate(polynomial, b, c):
    """Substitute g_b=x_b+x_c and g_c=x_b-x_c using integers.

    The unscaled coordinates x_b,x_c are independent variance-1/2 Gaussian
    coordinates. Multiplying both by sqrt(2) makes the rotation orthogonal
    and has no effect on zero-face restrictions.
    """
    result = Counter()
    for term, value in polynomial.items():
        choices = [
            ((b, 1), (c, 1)) if label == b else
            ((b, 1), (c, -1)) if label == c else ((label, 1),)
            for label in term
        ]
        for choice in product(*choices):
            signed_value = value
            for _, sign in choice:
                signed_value *= sign
            result[tuple(sorted(label for label, _ in choice))] += signed_value
    return nonzero(result)


def surviving_faces(entries, factors, b, c):
    """A face survives exactly when a matrix monomial omits all its factors."""
    missing_sets = {
        frozenset(factors).difference(term)
        for row in entries
        for entry in row
        for term in rotate(entry, b, c)
    }
    return missing_sets


def largest_crossing(entries, factors, b, c):
    return max(map(len, surviving_faces(entries, factors, b, c)), default=-1)


def value_at(polynomial, draw):
    result = 0
    for term, coefficient in polynomial.items():
        term_value = coefficient
        for label in term:
            term_value *= draw.get(label, 0)
        result += term_value
    return result


def active_three_cases():
    for scores in combinations(range(1, 16), 6):
        polynomial = pfaffian(scores)
        if len({label for term in polynomial for label in term}) == 3:
            yield scores, polynomial


def symplectic_transforms():
    """Enumerate binary linear maps through images of an ordered symplectic basis."""
    domain_basis = (1, 3, 4, 12)

    def linear_image(vector, basis):
        result = 0
        for coordinate, label in zip(vector, basis):
            if coordinate:
                result ^= label
        return result

    vectors = tuple(product((0, 1), repeat=4))
    domain = {linear_image(vector, domain_basis): vector for vector in vectors}
    for a, b, c, d in permutations(range(1, 16), 4):
        if not bracket(a, b)[0] or not bracket(c, d)[0]:
            continue
        if any(bracket(left, right)[0] for left, right in product((a, b), (c, d))):
            continue
        yield tuple(linear_image(domain[label], (a, b, c, d)) for label in range(16))


WORKED_SCORES = (1, 2, 4, 5, 6, 8)


class ProductFaceChecks(unittest.TestCase):
    def test_adjugate_sign_and_coupled_matrix(self):
        scores = WORKED_SCORES
        draw = {label: label - 4 for label in range(1, 16)}
        adjugate = skew_adjugate(scores)
        omitted, coupled = coupled_numerator(scores, adjugate)
        determinant_root = value_at(pfaffian(scores), draw)
        self.assertNotEqual(determinant_root, 0)

        def entry(left, right):
            sign, label = bracket(left, right)
            return sign * draw.get(label, 0)

        for i, left in enumerate(scores):
            for j in range(len(scores)):
                actual = sum(entry(left, right) * value_at(adjugate[k][j], draw)
                             for k, right in enumerate(scores))
                self.assertEqual(actual, determinant_root if i == j else 0)
            for j, right in enumerate(omitted):
                actual = sum(value_at(adjugate[i][k], draw) * entry(middle, right)
                             for k, middle in enumerate(scores))
                self.assertEqual(value_at(coupled[i][j], draw), actual)

    def test_all_360_rotated_products_and_coupled_crossings(self):
        counts = Counter()
        for scores, polynomial in active_three_cases():
            a, b, c, sign = rotated_product(polynomial)
            factors = (a, b, c)
            self.assertEqual(rotate(polynomial, b, c), {tuple(sorted(factors)): 4 * sign})
            adjugate = skew_adjugate(scores)
            _, coupled = coupled_numerator(scores, adjugate)
            faces = surviving_faces(coupled, factors, b, c)
            self.assertEqual({face for face in faces if len(face) == 2},
                             {frozenset((a, b)), frozenset((a, c))})
            counts[largest_crossing(adjugate, factors, b, c),
                   max(map(len, faces), default=-1)] += 1
        self.assertEqual(counts, {(2, 2): 360})

    def test_all_360_cases_are_one_symplectic_orbit(self):
        transforms = tuple(symplectic_transforms())
        self.assertEqual(len(transforms), 720)
        self.assertEqual(len(set(transforms)), 720)
        orbit = {tuple(sorted(transform[label] for label in WORKED_SCORES))
                 for transform in transforms}
        self.assertEqual(orbit, {scores for scores, _ in active_three_cases()})

    def test_worked_crossing_has_exact_rank_four_and_couples(self):
        scores = WORKED_SCORES
        a, b, c, _ = rotated_product(pfaffian(scores))
        adjugate = skew_adjugate(scores)
        omitted, coupled = coupled_numerator(scores, adjugate)
        selected_entry = rotate(coupled[0][omitted.index(9)], b, c)
        restriction = {term: value for term, value in selected_entry.items()
                       if {a, b}.isdisjoint(term)}
        self.assertEqual(restriction, {(c, 13, 14): 1})

        # x_a=x_b=0, x_c=g_13=g_14=1 in the integer parametrization.
        draw = {b: 1, c: -1, 13: 1, 14: 1}
        self.assertEqual(value_at(pfaffian(scores), draw), 0)
        self.assertEqual(value_at(pfaffian((1, 2, 5, 8)), draw), 1)
        for other_score in scores:
            sign, label = bracket(4, other_score)
            self.assertEqual(sign * draw.get(label, 0), 0)
        sign, label = bracket(4, 9)
        self.assertEqual(sign * draw.get(label, 0), 1)
        self.assertEqual(value_at(coupled[0][omitted.index(9)], draw), 1)


def print_examples():
    scores = WORKED_SCORES
    polynomial = pfaffian(scores)
    a, b, c, _ = rotated_product(polynomial)
    omitted, coupled = coupled_numerator(scores, skew_adjugate(scores))
    transformed = rotate(coupled[0][omitted.index(9)], b, c)
    restriction = {term: value for term, value in transformed.items()
                   if {a, b}.isdisjoint(term)}
    print("Worked retained labels (I=0, X=1, Y=2, Z=3 per qubit):", scores)
    print("Original Pfaffian monomials:", polynomial)
    print("Rotated factors and Pfaffian monomials:", (a, b, c), rotate(polynomial, b, c))
    print("Coupled two-factor crossing:", (a, b))
    print("Retained and omitted labels of numerator entry: (1, 9)")
    print("Restricted coupled numerator entry:", restriction)
    histogram = Counter()
    for scores, polynomial in active_three_cases():
        a, b, c, _ = rotated_product(polynomial)
        factors = (a, b, c)
        adjugate = skew_adjugate(scores)
        _, coupled = coupled_numerator(scores, adjugate)
        histogram[largest_crossing(adjugate, factors, b, c),
                  largest_crossing(coupled, factors, b, c)] += 1
    print("Largest cofactor crossing | Largest coupled crossing | Count")
    for (cofactors, coupling), count in sorted(histogram.items()):
        print(f"{cofactors:25d} | {coupling:24d} | {count:5d}")
    print("All maximal coupled faces are the two pairs containing the singleton factor.")
    maps = tuple(symplectic_transforms())
    orbit = {tuple(sorted(transform[label] for label in WORKED_SCORES)) for transform in maps}
    print(f"Symplectic maps: {len(maps)}, orbit size: {len(orbit)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--examples", action="store_true")
    options = parser.parse_args()
    if options.examples:
        print_examples()
    else:
        unittest.main(argv=[__file__], verbosity=2)
