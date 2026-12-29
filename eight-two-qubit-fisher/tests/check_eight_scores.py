#!/usr/bin/env python3
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact certificates for eight retained two-qubit Pauli observables."""

import argparse
from collections import Counter
from functools import cache
from itertools import combinations
import unittest

from check_pauli_fisher_orbits import (
    LABELS, bracket, coupling_entry, derivative, duad_labels, evaluate,
    monomial_text, pfaffian, symplectic_maps,
)


def labels(text):
    """Translate printed hexadecimal Pauli labels to integers."""
    return tuple(int(character, 16) for character in text)


@cache
def orbit_partition():
    maps = tuple(symplectic_maps())
    unclassified = set(combinations(LABELS, 8))
    counts = {}
    while unclassified:
        representative = min(unclassified)
        orbit = {
            tuple(sorted(transform[label] for label in representative))
            for transform in maps
        }
        counts[representative] = len(orbit)
        unclassified.difference_update(orbit)
    return counts


def multiply(left, right):
    terms = Counter()
    for a, coefficient_a in left.items():
        for b, coefficient_b in right.items():
            terms[tuple(sorted(a + b))] += coefficient_a * coefficient_b
    return {term: coefficient for term, coefficient in terms.items() if coefficient}


def matrix_has_nonzero_determinant(matrix):
    a, b, c, d = matrix
    left = multiply(a, d)
    right = multiply(b, c)
    return any(left.get(term, 0) != right.get(term, 0) for term in left.keys() | right.keys())


def square_free_monomial_or_rank_two_quadratic(polynomial):
    """A nonzero form with quadratic small-ball bound O(t log(1/t))."""
    if not polynomial:
        return False
    variables = tuple(sorted({label for monomial in polynomial for label in monomial}))
    positions = {label: i for i, label in enumerate(variables)}
    doubled_form = [[0] * len(variables) for _ in variables]
    for (a, b), coefficient in polynomial.items():
        row, column = positions[a], positions[b]
        doubled_form[row][column] += coefficient
        doubled_form[column][row] += coefficient
    pairs = tuple(combinations(range(len(variables)), 2))
    return any(
        doubled_form[i][k] * doubled_form[j][l]
        != doubled_form[i][l] * doubled_form[j][k]
        for i, j in pairs
        for k, l in pairs
    )


def small_ball_entries(matrix):
    """Find two rank-at-least-two quadratics on disjoint draws."""
    for left, right in combinations(matrix, 2):
        if not square_free_monomial_or_rank_two_quadratic(left):
            continue
        if not square_free_monomial_or_rank_two_quadratic(right):
            continue
        variables_left = {label for monomial in left for label in monomial}
        variables_right = {label for monomial in right for label in monomial}
        if variables_left.isdisjoint(variables_right):
            return left, right
    return None


def free_pair(polynomial, pair):
    return all(sum(monomial.count(label) for label in pair) <= 1 for monomial in polynomial)


def coefficient_matrix(polynomial, first_pair, second_pair):
    return tuple(
        derivative(derivative(polynomial, a), b)
        for a in first_pair
        for b in second_pair
    )


def conditional_certificate(polynomial):
    """Search a constant finite list of Gaussian pairs."""
    variables = sorted({label for monomial in polynomial for label in monomial})
    pairs = [pair for pair in combinations(variables, 2) if free_pair(polynomial, pair)]
    for first_pair, second_pair in combinations(pairs, 2):
        if not set(first_pair).isdisjoint(second_pair):
            continue
        matrix = coefficient_matrix(polynomial, first_pair, second_pair)
        if matrix_has_nonzero_determinant(matrix) and (entries := small_ball_entries(matrix)):
            return first_pair, second_pair, entries
    return None


def bivector_bracket(first, second):
    """Bracket of elementary real skews with +1 in the upper triangle."""
    i, j = first
    k, l = second
    terms = []
    if j == k:
        terms.append((i, l, 1))
    if i == l:
        terms.append((j, k, 1))
    if j == l:
        terms.append((i, k, -1))
    if i == k:
        terms.append((j, l, -1))
    for left, right, sign in terms:
        if left != right:
            return (left, right, sign) if left < right else (right, left, -sign)
    return 0, 0, 0


SINGULAR = labels("12345678")
TRIPLE = labels("1245689a")
BIPARTITE = labels("12478bde")
NORM_PRODUCT = labels("12349abd")
SHIFTED_CIRCLE = labels("12349adf")


class EightScoreChecks(unittest.TestCase):
    def test_orbit_partition_and_affine_certificates(self):
        partition = orbit_partition()
        self.assertEqual(len(partition), 24)
        self.assertEqual(sum(partition.values()), 6435)
        exceptional = {}
        for scores, count in partition.items():
            polynomial = pfaffian(scores)
            if not polynomial or conditional_certificate(polynomial) is None:
                exceptional[scores] = count
        self.assertEqual(
            exceptional,
            {
                SINGULAR: 120, TRIPLE: 90, BIPARTITE: 15,
                NORM_PRODUCT: 180, SHIFTED_CIRCLE: 90,
            },
        )

    def test_exceptional_coefficient_matrices(self):
        polynomial = pfaffian(NORM_PRODUCT)
        first, second = (1, 9), (4, 13)
        self.assertTrue(free_pair(polynomial, first))
        self.assertTrue(free_pair(polynomial, second))
        self.assertEqual(
            coefficient_matrix(polynomial, first, second),
            (
                {(10, 14): -1, (11, 15): -1},
                {(2, 15): -1, (3, 14): 1},
                {(2, 14): 1, (3, 15): 1},
                {(10, 15): 1, (11, 14): -1},
            ),
        )
        self.assertTrue(matrix_has_nonzero_determinant(coefficient_matrix(polynomial, first, second)))

        polynomial = pfaffian(SHIFTED_CIRCLE)
        first, second = (1, 10), (4, 15)
        self.assertTrue(free_pair(polynomial, first))
        self.assertTrue(free_pair(polynomial, second))
        self.assertEqual(
            coefficient_matrix(polynomial, first, second),
            ({(11, 11): -1, (14, 14): 1}, {}, {}, {(11, 11): 1, (14, 14): -1}),
        )
        shifts = tuple(
            {term: coefficient for term, coefficient in derivative(polynomial, label).items()
             if set(term).isdisjoint(second)}
            for label in first
        )
        self.assertEqual(
            shifts,
            ({(2, 11, 13): -1, (3, 9, 14): 1}, {(2, 3, 14): 1, (9, 11, 13): 1}),
        )

    def test_signed_bivector_model_for_complete_bipartite_orbit(self):
        duads = duad_labels()
        signs = {label: -1 if label in (1, 2, 4, 8) else 1 for label in LABELS}
        for left, right in combinations(LABELS, 2):
            pauli_sign, output = bracket(left, right)
            first_vertex, second_vertex, bivector_sign = bivector_bracket(duads[left], duads[right])
            if pauli_sign:
                self.assertEqual(duads[output], (first_vertex, second_vertex))
                self.assertEqual(pauli_sign * signs[output], signs[left] * signs[right] * bivector_sign)
            else:
                self.assertEqual(bivector_sign, 0)
        centers = {1, 4}
        self.assertEqual(
            {duads[label] for label in BIPARTITE},
            {tuple(sorted((center, leaf))) for center in centers for leaf in set(range(6)) - centers},
        )

    def test_triple_crossing_and_singular_rank(self):
        quadratic = {
            (3, 3): 1, (12, 12): -1, (7, 7): -1,
            (11, 11): -1, (13, 13): 1, (14, 14): 1,
        }
        self.assertEqual(pfaffian(TRIPLE), multiply({(3, 12): 1}, quadratic))
        draw = {1: 1, 7: 1, 13: 1}
        self.assertEqual(evaluate(quadratic, draw), 0)
        self.assertEqual(evaluate(derivative(quadratic, 13), draw), 2)
        self.assertEqual(evaluate(coupling_entry(TRIPLE, 2, 11), draw), 1)
        self.assertEqual(pfaffian(SINGULAR), {})
        self.assertTrue(pfaffian(labels("123458")))
        self.assertEqual(evaluate(coupling_entry(SINGULAR, 1, 9), {1: 1, 12: 1}), 1)


def print_examples():
    print("Scores | Orbit size | Affine pair A | Affine pair B | Disjoint residual coefficient witnesses")
    for scores, count in orbit_partition().items():
        polynomial = pfaffian(scores)
        certificate = conditional_certificate(polynomial) if polynomial else None
        if certificate:
            first, second, entries = certificate
            print(scores, count, first, second, *(monomial_text(entry) for entry in entries), sep=" | ")
        else:
            print(scores, count, "structural exception", sep=" | ")
    print("Triple crossing: g1=g7=g13=1, numerator entry (2,11)=1.")
    print("Singular coupling witness: g1=g12=1, numerator entry (1,9)=1.")
    print("Counts: 6225 log, 90 log³, 120 inverse-slack.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--examples", action="store_true")
    options = parser.parse_args()
    if options.examples:
        print_examples()
    else:
        unittest.main(argv=[__file__], verbosity=2)
