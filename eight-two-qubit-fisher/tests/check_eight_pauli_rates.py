#!/usr/bin/env python3
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact certificates for all eight-score two-qubit Pauli orbits."""

import argparse
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import prod
import unittest


PHASE = ((0, 0, 0, 0), (0, 0, 1, 3), (0, 3, 0, 1), (0, 1, 3, 0))
LABELS = range(1, 16)
RANK_SIX = "12345678"
THREE_FACTORS = "1245689a"
BIPARTITE = "12478bde"
RADIAL_PRODUCT = "1234568f"
RADIAL_PAIR = "12349abd"

# First pair is jointly free in the Pfaffian. Each later pair differentiates
# the two coefficient polynomials in separate affine variables; '-' is a skip.
# Signed linear factors of the terminal polynomials are given up to overall sign.
# Each hexadecimal letter stands for the correspondingly labeled Gaussian.
REDUCTIONS = {
    "12345689": ("12 -3", "7 c-d c+d", "b c"),
    "1234568b": ("12 ae", "c 3", "f 7"),
    "1234568c": ("13 76 9e", "c", "8"),
    "1234568d": ("12 d3", "7 9", "c f"),
    "1234569a": ("19 c-", "e 7", "d 3-7 3+7"),
    "1234569d": ("12 73 8b", "d", "9"),
    "1234569e": ("16 c8", "a 7", "d 3"),
    "1234589e": ("12 f6", "c-d c+d", "d 7"),
    "123458ac": ("12 84", "b d", "e 7"),
    "123458ad": ("12 85", "b c", "e 7"),
    "123458af": ("12", "d b-e b+e", "e d-7 d+7"),
    "123458de": ("12 85", "c f", "a 7"),
    "123458ef": ("2e 6- b1", "7", "a d"),
    "123459ab": ("6c d- -2 1e", "3", "9"),
    "123459ad": ("12 d3", "b 8", "7 9"),
    "123459af": ("12 -3", "c b-e b+e", "b 7"),
    "12348def": ("12 e- -7 6f", "9", "a"),
    "12349adf": ("1a 4- -2", "b-e b+e", "e 3"),
    "123569ad": ("12 -f 4-", "b 3", "c-3 c+3"),
}


def parse_labels(text):
    return tuple(int(digit, 16) for digit in text)


def label_string(scores):
    return "".join(format(label, "x") for label in scores)


@cache
def bracket(left, right):
    """Signed label of the normalized bracket -i[P_left,P_right]/2."""
    exponent = PHASE[left & 3][right & 3] + PHASE[left >> 2][right >> 2]
    return (0, 1, 0, -1)[exponent % 4], left ^ right


def clean(terms):
    return {term: coefficient for term, coefficient in terms.items() if coefficient}


@cache
def pfaffian(scores):
    if not scores:
        return {(): 1}
    polynomial = Counter()
    for index, second in enumerate(scores[1:], start=1):
        sign, label = bracket(scores[0], second)
        if sign:
            minor = scores[1:index] + scores[index + 1:]
            for term, coefficient in pfaffian(minor).items():
                polynomial[tuple(sorted(term + (label,)))] += (-1) ** (index + 1) * sign * coefficient
    return clean(polynomial)


def evaluate(polynomial, draw):
    return sum(coefficient * prod(draw.get(label, 0) for label in term)
               for term, coefficient in polynomial.items())


def derivative(polynomial, label):
    result = Counter()
    for term, coefficient in polynomial.items():
        count = term.count(label)
        if count:
            remainder = list(term)
            remainder.remove(label)
            result[tuple(remainder)] += count * coefficient
    return clean(result)


def adjugate_entry(scores, row, column):
    if row == column:
        return {}
    minor = tuple(score for i, score in enumerate(scores) if i not in (row, column))
    sign = (-1) ** (row + column) * (1 if row < column else -1)
    return {term: sign * value for term, value in pfaffian(minor).items()}


def coupling_entry(scores, retained, omitted):
    row = scores.index(retained)
    result = Counter()
    for column, middle in enumerate(scores):
        sign, noise = bracket(middle, omitted)
        if sign:
            for term, coefficient in adjugate_entry(scores, row, column).items():
                result[tuple(sorted(term + (noise,)))] += sign * coefficient
    return clean(result)


def linear_image(coordinates, basis):
    image = 0
    for coordinate, label in zip(coordinates, basis):
        if coordinate:
            image ^= label
    return image


def symplectic_maps():
    basis = (1, 3, 4, 12)
    coordinates = {linear_image(bits, basis): bits for bits in product((0, 1), repeat=4)}
    for a, b, c, d in permutations(LABELS, 4):
        if not bracket(a, b)[0] or not bracket(c, d)[0]:
            continue
        if any(bracket(left, right)[0] for left, right in product((a, b), (c, d))):
            continue
        yield tuple(linear_image(coordinates[label], (a, b, c, d)) for label in range(16))


def duad_labels():
    """Map the symplectic frame to edges in the even-weight quotient."""
    basis = (1, 3, 4, 12)
    duad_basis = (0b000011, 0b000101, 0b011000, 0b101000)
    answer = {}
    for bits in product((0, 1), repeat=4):
        label = linear_image(bits, basis)
        if label:
            image = linear_image(bits, duad_basis)
            if image.bit_count() == 4:
                image ^= 0b111111
            answer[label] = tuple(i + 1 for i in range(6) if (image >> i) & 1)
    return answer


def graph_orbit(edges):
    """Canonical edge set under all vertex relabelings."""
    return {
        frozenset(tuple(sorted((mapping[i - 1], mapping[j - 1]))) for i, j in edges)
        for mapping in permutations(range(1, 7))
    }


@cache
def orbits():
    maps = tuple(symplectic_maps())
    remaining = set(combinations(LABELS, 8))
    orbit_table = {}
    while remaining:
        representative = min(remaining)
        orbit = {tuple(sorted(transform[label] for label in representative)) for transform in maps}
        remaining.difference_update(orbit)
        orbit_table[label_string(representative)] = len(orbit)
    return orbit_table


def multiply(left, right):
    terms = Counter()
    for first, a in left.items():
        for second, b in right.items():
            terms[tuple(sorted(first + second))] += a * b
    return clean(terms)


def sum_polynomials(*polynomials):
    terms = Counter()
    for polynomial in polynomials:
        terms.update(polynomial)
    return clean(terms)


def monomial(labels, coefficient=1):
    return {tuple(sorted(parse_labels(labels))): coefficient}


def linear_factor(text):
    if len(text) == 1:
        return monomial(text)
    return sum_polynomials(monomial(text[0]), monomial(text[2], 1 if text[1] == "+" else -1))


def expanded_factors(text):
    polynomial = {(): 1}
    for token in text.split():
        polynomial = multiply(polynomial, linear_factor(token))
    return polynomial


def terminal_blocks_are_integrable(terms):
    """Each independent block contains at most three distinct lines in two dimensions."""
    forms = [linear_factor(token) for token in terms.split()]
    pending = set(range(len(forms)))
    variables = [{term[0] for term in form} for form in forms]
    while pending:
        component = {pending.pop()}
        support = set().union(*(variables[i] for i in component))
        while new := {i for i in pending if variables[i] & support}:
            component.update(new)
            pending.difference_update(new)
            support.update(*(variables[i] for i in new))
        if len(support) == 1:
            if len(component) != 1:
                return False
        elif len(support) == 2 and len(component) <= 3:
            normalized = set()
            for i in component:
                coefficients = tuple(forms[i].get((j,), 0) for j in sorted(support))
                sign = 1 if next(value for value in coefficients if value) > 0 else -1
                normalized.add(tuple(sign * value for value in coefficients))
            if len(normalized) != len(component):
                return False
        else:
            return False
    return True


def classify(representative):
    if representative == RANK_SIX:
        return "inverse slack"
    if representative == THREE_FACTORS:
        return "log cubed"
    return "ordinary log"


class EightScoreChecks(unittest.TestCase):
    def test_exhaustive_partition(self):
        table = orbits()
        self.assertEqual(set(table), set(REDUCTIONS) | {
            RANK_SIX, THREE_FACTORS, BIPARTITE, RADIAL_PRODUCT, RADIAL_PAIR,
        })
        counts = Counter()
        for representative, size in table.items():
            counts[classify(representative)] += size
        self.assertEqual(counts, {"inverse slack": 120, "log cubed": 90, "ordinary log": 6225})
        self.assertEqual(sum(counts.values()), 6435)

    def test_duad_graph_mapping(self):
        duads = duad_labels()
        self.assertEqual(set(duads.values()), set(combinations(range(1, 7), 2)))
        for left, right in combinations(LABELS, 2):
            self.assertEqual(bool(bracket(left, right)[0]),
                             len(set(duads[left]) & set(duads[right])) == 1)
        kernel_graph = set(combinations((1, 2, 3, 6), 2)) | {(4, 5), (5, 6)}
        triple_graph = {tuple(sorted(edge)) for edge in product((1, 3, 5), (2, 4, 6))}
        triple_graph.remove((2, 5))
        self.assertEqual({duads[label] for label in parse_labels(RANK_SIX)}, kernel_graph)
        self.assertEqual({duads[label] for label in parse_labels(THREE_FACTORS)}, triple_graph)
        self.assertEqual(len(graph_orbit(kernel_graph)), 120)
        self.assertEqual(len(graph_orbit(triple_graph)), 90)
        self.assertEqual({duads[label] for label in parse_labels(BIPARTITE)},
                         {tuple(sorted(edge)) for edge in product((2, 5), (1, 3, 4, 6))})

    def test_recursive_conditional_certificates(self):
        for representative, (sequence, factors_left, factors_right) in REDUCTIONS.items():
            with self.subTest(representative=representative):
                polynomial = pfaffian(parse_labels(representative))
                first, *rest = sequence.split()
                i, j = parse_labels(first)
                self.assertTrue(all(term.count(i) + term.count(j) <= 1 for term in polynomial))
                left, right = derivative(polynomial, i), derivative(polynomial, j)
                for pair in rest:
                    i = int(pair[0], 16) if pair[0] != "-" else None
                    j = int(pair[1], 16) if pair[1] != "-" else None
                    self.assertTrue(i is None or all(term.count(i) <= 1 for term in left))
                    self.assertTrue(i is None or all(i not in term for term in right))
                    self.assertTrue(j is None or all(term.count(j) <= 1 for term in right))
                    self.assertTrue(j is None or all(j not in term for term in left))
                    left = derivative(left, i) if i is not None else left
                    right = derivative(right, j) if j is not None else right
                for actual, factors in ((left, factors_left), (right, factors_right)):
                    expected = expanded_factors(factors)
                    self.assertIn(actual, (expected, {term: -value for term, value in expected.items()}))
                self.assertTrue(terminal_blocks_are_integrable(factors_left + " " + factors_right))

    def test_special_radial_certificates(self):
        p = pfaffian(parse_labels(RADIAL_PRODUCT))
        free = parse_labels("1256")
        self.assertTrue(all(sum(term.count(j) for j in free) <= 1 for term in p))
        coefficients = [derivative(p, j) for j in free]
        variance = sum_polynomials(*(multiply(a, a) for a in coefficients))
        expected = {(): 1}
        for pair in ("bc", "de", "37"):
            expected = multiply(expected, sum_polynomials(*(monomial(x * 2) for x in pair)))
        self.assertEqual(variance, expected)

        p = pfaffian(parse_labels(RADIAL_PAIR))
        free = parse_labels("19")
        self.assertTrue(all(sum(term.count(j) for j in free) <= 1 for term in p))
        a, b = [derivative(p, j) for j in free]
        form_a = sum_polynomials(monomial("ae4", -1), monomial("bf4", -1),
                                 monomial("de3"), monomial("df2", -1))
        form_b = sum_polynomials(monomial("adf"), monomial("bde", -1),
                                 monomial("e24"), monomial("f34"))
        self.assertEqual((a, b), (form_a, form_b))
        free = parse_labels("ab23")
        self.assertTrue(all(sum(term.count(j) for j in free) <= 1 for term in a.keys() | b.keys()))
        a_coefficients, b_coefficients = ([derivative(f, j) for j in free] for f in (a, b))
        covariance = sum_polynomials(*(multiply(x, y) for x, y in zip(a_coefficients, b_coefficients)))
        self.assertFalse(covariance)
        expected = multiply(sum_polynomials(monomial("44"), monomial("dd")),
                            sum_polynomials(monomial("ee"), monomial("ff")))
        for coefficients in (a_coefficients, b_coefficients):
            self.assertEqual(sum_polynomials(*(multiply(c, c) for c in coefficients)), expected)

    def test_bipartite_skew_block(self):
        first, second = parse_labels("12b7"), parse_labels("ed48")
        signs = (1, -1, -1, 1)
        self.assertEqual(label_string(sorted(first + second)), BIPARTITE)
        for i, j in product(range(4), repeat=2):
            sign, noise = bracket(second[i], second[j])
            self.assertEqual(bracket(first[i], first[j]), (sign * signs[i] * signs[j], noise))
            cross_sign, cross_label = bracket(first[i], second[j])
            self.assertEqual(cross_sign * signs[j], int(i == j))
            if i == j:
                self.assertEqual(cross_label, 15)

    def test_singular_and_triple_crossing_witnesses(self):
        singular = parse_labels(RANK_SIX)
        self.assertFalse(pfaffian(singular))
        draw = {1: 1, 12: 1}
        self.assertEqual(evaluate(coupling_entry(singular, 1, 9), draw), 1)

        scores = parse_labels(THREE_FACTORS)
        q = sum_polynomials(*(monomial(x * 2) for x in "de3"),
                            *(monomial(x * 2, -1) for x in "bc7"))
        self.assertEqual(pfaffian(scores), multiply(monomial("3c"), q))
        draw = {1: 1, 11: -1, 13: -1}
        self.assertEqual(evaluate(q, draw), 0)
        self.assertEqual(evaluate(derivative(q, 13), draw), -2)
        self.assertEqual(evaluate(coupling_entry(scores, 2, 7), draw), 1)


def print_examples():
    counts = Counter()
    print("Hex Pauli labels | Orbit size | Exact order | Derivative sequence")
    for representative, size in orbits().items():
        kind = classify(representative)
        counts[kind] += size
        sequence = REDUCTIONS.get(representative, ("special",))[0]
        print(representative, size, kind, sequence, sep=" | ")
    print("Rate totals:", dict(counts))
    print("Singular witness: g1=gc=1 gives N_(1,9)=1, others zero")
    print("Triple crossing: g1=1, gb=gd=-1 gives N_(2,7)=1, others zero")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--examples", action="store_true")
    options = parser.parse_args()
    if options.examples:
        print_examples()
    else:
        unittest.main(argv=[__file__], verbosity=2)
