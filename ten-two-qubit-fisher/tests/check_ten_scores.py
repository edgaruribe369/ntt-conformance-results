#!/usr/bin/env python3
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact certificates for all ten-score two-qubit Pauli Fisher classes."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import prod
import argparse
import unittest

LABELS = tuple(range(1, 16))
KERNEL = "12349abdef"
DOUBLE_LOG = "12345689af"
ROTATIONAL = "12345678de"


def labels(text):
    return tuple(int(character, 16) for character in text)


def render(scores):
    return "".join(format(label, "x") for label in scores)


def pauli_action(label, state):
    """Act on a computational-basis state and return the phase exponent."""
    image = state
    phase = 0
    for place in (0, 1):
        axis = (label >> (2 * place)) & 3
        bit = (state >> place) & 1
        if axis in (1, 2):
            image ^= 1 << place
        if axis == 2:
            phase += 1 + 2 * bit
        elif axis == 3:
            phase += 2 * bit
    return image, phase % 4


@cache
def bracket(left, right):
    middle, first_phase = pauli_action(right, 0)
    target, second_phase = pauli_action(left, middle)
    expected, target_phase = pauli_action(left ^ right, 0)
    assert target == expected
    return (0, 1, 0, -1)[(first_phase + second_phase - target_phase) % 4], left ^ right


def remove_zeros(polynomial):
    return {monomial: value for monomial, value in polynomial.items() if value}


def polynomial(*terms):
    """Create a signed integer polynomial from strings of Pauli noise labels."""
    result = Counter()
    for coefficient, monomial in terms:
        result[tuple(sorted(labels(monomial)))] += coefficient
    return remove_zeros(result)


def multiply(*factors):
    result = {(): 1}
    for factor in factors:
        combined = Counter()
        for one, a in result.items():
            for two, b in factor.items():
                combined[tuple(sorted(one + two))] += a * b
        result = remove_zeros(combined)
    return result


def subtract(left, right):
    result = Counter(left)
    result.subtract(right)
    return remove_zeros(result)


def evaluate(terms, draw):
    return sum(value * prod(draw.get(label, 0) for label in monomial)
               for monomial, value in terms.items())


def derivative(terms, label):
    result = Counter()
    for monomial, coefficient in terms.items():
        if label in monomial:
            residual = list(monomial)
            residual.remove(label)
            result[tuple(residual)] += coefficient * monomial.count(label)
    return remove_zeros(result)


@cache
def pfaffian(scores):
    if not scores:
        return {(): 1}
    result = Counter()
    for position, partner in enumerate(scores[1:], 1):
        sign, label = bracket(scores[0], partner)
        if sign:
            minor = scores[1:position] + scores[position + 1:]
            for monomial, coefficient in pfaffian(minor).items():
                result[tuple(sorted(monomial + (label,)))] += (
                    (-1) ** (position + 1) * sign * coefficient
                )
    return remove_zeros(result)


def coupling_entry(scores, retained, omitted, draw):
    row = scores.index(retained)
    result = 0
    for column, middle in enumerate(scores):
        if row == column:
            continue
        minor = tuple(score for index, score in enumerate(scores)
                      if index not in (row, column))
        cofactor_sign = (-1) ** (row + column) * (1 if row < column else -1)
        sign, label = bracket(middle, omitted)
        result += (cofactor_sign * evaluate(pfaffian(minor), draw)
                   * sign * draw.get(label, 0))
    return result


def image(bits, basis):
    answer = 0
    for bit, basis_label in zip(bits, basis):
        if bit:
            answer ^= basis_label
    return answer


def symplectic_maps():
    source_frame = (1, 3, 4, 12)
    coordinates = {image(bits, source_frame): bits
                   for bits in product((0, 1), repeat=4)}
    for a, b, c, d in permutations(LABELS, 4):
        if not bracket(a, b)[0] or not bracket(c, d)[0]:
            continue
        if any(bracket(left, right)[0] for left, right in product((a, b), (c, d))):
            continue
        yield tuple(image(coordinates[label], (a, b, c, d)) for label in range(16))


@cache
def orbits():
    maps = tuple(symplectic_maps())
    remaining = set(combinations(LABELS, 10))
    result = {}
    while remaining:
        representative = min(remaining)
        orbit = {tuple(sorted(transform[label] for label in representative))
                 for transform in maps}
        remaining.difference_update(orbit)
        result[render(representative)] = len(orbit)
    return result


def duads():
    basis = (1, 3, 4, 12)
    edges = (0b000011, 0b000101, 0b011000, 0b101000)
    result = {}
    for bits in product((0, 1), repeat=4):
        label = image(bits, basis)
        mask = image(bits, edges)
        if mask.bit_count() == 4:
            mask ^= 0b111111
        if label:
            result[label] = tuple(place for place in range(6) if mask & (1 << place))
    return result


def bivector_bracket(first, second):
    a, b = first
    c, d = second
    for sign, pair in ((int(b == c), (a, d)), (-int(b == d), (a, c)),
                       (-int(a == c), (b, d)), (int(a == d), (b, c))):
        if sign:
            return sign * (1 if pair[0] < pair[1] else -1), tuple(sorted(pair))
    return 0, ()


# Each record states the free score-noise pair, the subsequent free coefficient
# pair, and the expected factorization of the corresponding determinant up to sign.
MINORS = {
    "123456789a": ("9a", "15", (((1, "c"), (-1, "d")),
                                  ((1, "c"), (1, "d")), ((1, "b"),),
                                  ((1, "c"),), ((1, "3"), (-1, "7")),
                                  ((1, "3"), (1, "7")))),
    "123456789c": ("89", "ef", (((1, "27"), (-1, "36")), ((1, "d"),),
                                  ((1, "12b"), (-1, "13a"),
                                   (-1, "56b"), (1, "57a")))),
    "12345689ac": ("12", "48", (((1, "3c"),), ((1, "77"), (1, "bb")),
                                  ((1, "dd"), (1, "ee")))),
    "12345689ad": ("12", "48", (((1, "3c"),), ((1, "77"), (1, "bb")),
                                  ((1, "c"), (-1, "e")),
                                  ((1, "c"), (1, "e")))),
    "12345689bc": ("16", "8f", (((1, "3ce"), (-1, "7bd")),
                                  ((1, "247"), (-1, "5ae")))),
    "12345689bd": ("16", "48", (((1, "3ef"), (1, "79c")),
                                  ((1, "27c"), (-1, "ade")))),
    "12345689be": ("19", "5e", (((1, "c"), (-1, "d")),
                                  ((1, "c"), (1, "d")), ((1, "c"),),
                                  ((1, "f"),), ((1, "a"), (-1, "f")),
                                  ((1, "a"), (1, "f")))),
    "12345689de": ("12", "4b", (((1, "3cf"), (-1, "7ad")),
                                  ((1, "33c"), (-1, "35a"), (1, "369"),
                                   (-1, "88c"), (1, "89d"), (1, "8ae")))),
    "12345689ef": ("2f", "1a", (((1, "77"), (1, "cc")), ((1, "bd"),),
                                  ((1, "33"), (1, "ee")))),
    "1234568bcf": ("12", "8b", (((1, "9d"), (1, "ae")), ((1, "7"),),
                                  ((1, "344"), (-1, "377"),
                                   (-1, "49e"), (1, "4ad")))),
    "1234568def": ("9a", "8f", ()),
    "1234569ade": ("15", "9d", (((1, "8f"), (-1, "bc")), ((1, "3"),),
                                  ((1, "334"), (-1, "477"),
                                   (-1, "78b"), (-1, "7cf")))),
}

ORBIT_SIZES = {
    "123456789a": 360, "123456789c": 360, "12345678de": 120,
    "12345689ac": 90, "12345689ad": 360, "12345689af": 60,
    "12345689bc": 360, "12345689bd": 72, "12345689be": 360,
    "12345689de": 360, "12345689ef": 180, "1234568bcf": 45,
    "1234568def": 180, "1234569ade": 90, "12349abdef": 6,
}


def minor(scores, first, second):
    entries = pfaffian(scores)
    a, b = labels(first)
    c, d = labels(second)
    assert all(sum(label in (a, b) for label in term) <= 1 for term in entries)
    row_a, row_b = derivative(entries, a), derivative(entries, b)
    assert all(sum(label in (c, d) for label in term) <= 1
               for term in row_a.keys() | row_b.keys())
    return subtract(multiply(derivative(row_a, c), derivative(row_b, d)),
                    multiply(derivative(row_a, d), derivative(row_b, c)))


def special_quintic():
    # The determinant is g7 times the quadratic form T in the four
    # coordinates g1,g2,g5,g6; coefficients depend on g3,g7,g13,g14.
    c = polynomial((1, "3"))
    g = polynomial((1, "7"))
    a = polynomial((1, "1"))
    b = polynomial((1, "2"))
    e = polynomial((1, "5"))
    f = polynomial((1, "6"))
    squares = polynomial((1, "11"), (1, "22"), (1, "55"), (1, "66"))
    h1 = polynomial((1, "1e"), (-1, "2d"))
    h2 = polynomial((1, "6e"), (1, "5d"))
    scalar = polynomial((1, "33"), (1, "77"), (-1, "dd"), (-1, "ee"))
    oriented_area = subtract(multiply(a, polynomial((-1, "5"))), multiply(b, f))
    return multiply(g, subtract(
        multiply(c, subtract(subtract(multiply(squares, g, g), multiply(h1, h1)),
                            multiply(h2, h2))),
        multiply(polynomial((-1, "")), g, scalar, oriented_area)))


def quadratic_factor():
    return polynomial((1, "33"), (1, "dd"), (1, "ee"),
                      (-1, "77"), (-1, "bb"), (-1, "cc"))


def cubic_terms():
    return {1: (1, "ce"), 10: (1, "7e"), 5: (-1, "bd"),
            6: (-1, "be"), 2: (-1, "cd"), 9: (1, "7d")}


class TenScoreChecks(unittest.TestCase):
    def assert_up_to_sign(self, actual, expected):
        self.assertIn(actual, (expected, {term: -value for term, value in expected.items()}))

    def test_all_orbits_and_rank_exception(self):
        self.assertEqual(orbits(), ORBIT_SIZES)
        self.assertEqual(sum(orbits().values()), 3003)
        self.assertEqual({name for name in orbits() if not pfaffian(labels(name))}, {KERNEL})
        self.assertEqual(pfaffian(labels("12349abd"))[labels("12df")], -1)
        self.assertEqual(set(MINORS) | {KERNEL, DOUBLE_LOG, ROTATIONAL}, set(orbits()))

    def test_nested_conditional_minors(self):
        for name, (first, second, factors) in MINORS.items():
            with self.subTest(name=name):
                expected = multiply(*(polynomial(*factor) for factor in factors))
                if not factors:
                    expected = special_quintic()
                self.assert_up_to_sign(minor(labels(name), first, second), expected)

    def test_quadratic_times_cubic_crossing(self):
        scores = labels(DOUBLE_LOG)
        Q = quadratic_factor()
        C = polynomial(*((sign, format(label, "x") + term)
                         for label, (sign, term) in cubic_terms().items()))
        self.assertEqual(pfaffian(scores), {term: -value for term, value in multiply(Q, C).items()})
        variance = {}
        for sign, term in cubic_terms().values():
            combined = Counter(variance)
            combined.update(multiply(polynomial((sign, term)), polynomial((sign, term))))
            variance = remove_zeros(combined)
        self.assertEqual(variance, multiply(polynomial((1, "dd"), (1, "ee")),
                                            polynomial((1, "77"), (1, "bb"), (1, "cc"))))
        draw = {1: 1, 7: 1, 13: 1}
        self.assertEqual(evaluate(Q, draw), 0)
        self.assertEqual(evaluate(C, draw), 0)
        self.assertEqual(evaluate(derivative(Q, 13), draw), 2)
        self.assertEqual(evaluate(derivative(Q, 9), draw), 0)
        self.assertEqual(evaluate(derivative(C, 9), draw), 1)
        self.assertEqual(coupling_entry(scores, 5, 11, draw), 1)

    def test_bivector_rotations_and_aligned_coefficients(self):
        encoding = duads()
        negative = {1, 2, 4, 8}
        for left, right in combinations(LABELS, 2):
            sign, output = bracket(left, right)
            bivector_sign, bivector_output = bivector_bracket(encoding[left], encoding[right])
            self.assertEqual(bool(sign), bool(bivector_sign))
            if sign:
                self.assertEqual(encoding[output], bivector_output)
                parity = sum(label in negative for label in (left, right, output)) % 2
                self.assertEqual(sign, bivector_sign * (-1) ** parity)
        scores = labels(ROTATIONAL)
        retained = {encoding[label] for label in scores}
        triple = {0, 2, 5}
        for point in (1, 3, 4):
            star = {tuple(sorted((point, other))) for other in triple}
            self.assertTrue(star <= retained or star.isdisjoint(retained))
        self.assertEqual({encoding[label] for label in (8, 13, 14)},
                         {tuple(sorted((4, other))) for other in triple})
        self.assertEqual({encoding[label] for label in (9, 10, 12)},
                         {tuple(sorted((3, other))) for other in triple})
        P = pfaffian(scores)
        self.assertTrue(all(sum(label in (9, 10, 12) for label in term) <= 1 for term in P))
        # At g_d=g_e=0 let r=g8 and v=g_f.
        A = polynomial((-1, "f1"), (1, "86"))
        B = polynomial((-1, "f2"), (-1, "85"))
        D = polynomial((1, "f5"), (-1, "82"))
        E = polynomial((1, "f6"), (1, "81"))
        expected = (
            multiply(polynomial((1, "f")), subtract(multiply(polynomial((1, "3")), A),
                                                    multiply(polynomial((-1, "7")), D))),
            multiply(polynomial((1, "f")), subtract(multiply(polynomial((1, "3")), B),
                                                    multiply(polynomial((-1, "7")), E))),
            subtract(multiply(B, D), multiply(A, E)),
        )
        for label, coefficient in zip((9, 10, 12), expected):
            actual = {term: value for term, value in derivative(P, label).items()
                      if 13 not in term and 14 not in term}
            self.assertEqual(actual, coefficient)


def print_examples():
    for name, size in orbits().items():
        rate = "inverse" if name == KERNEL else "log²" if name == DOUBLE_LOG else "log"
        print(name, size, rate)
    print("Totals: 2937 log, 60 log², 6 inverse.")
    print("Coupled rank-eight witness for", DOUBLE_LOG, ": g1=g7=g13=1; N[5,11]=1.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--examples", action="store_true")
    options = parser.parse_args()
    if options.examples:
        print_examples()
    else:
        unittest.main(argv=[__file__], verbosity=2)
