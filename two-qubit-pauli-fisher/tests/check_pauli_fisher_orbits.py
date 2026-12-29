#!/usr/bin/env python3
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact orbit and rate certificates for six retained two-qubit Pauli scores."""

import argparse
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import prod
import unittest


# Local digits 0, 1, 2, 3 mean I, X, Y, Z. Entries are powers of i.
PHASE = ((0, 0, 0, 0), (0, 0, 1, 3), (0, 3, 0, 1), (0, 1, 3, 0))
LABELS = range(1, 16)
SIZES = {"inverse": 115, "log": 2730, "log²": 2160}

# Each draw sets its listed coordinates to one and all others to zero.
DET_WITNESSES = {
    (1, 2, 3, 4, 5, 8): ((2, 13), 2, 9, -1),
    (1, 2, 3, 4, 5, 9): ((2, 11), 4, 7, -1),
    (1, 2, 3, 4, 5, 10): ((3, 9), 4, 6, 1),
    (1, 2, 3, 4, 8, 13): ((2, 5), 4, 7, 1),
    (1, 2, 4, 7, 8, 13): ((3, 12), 7, 14, 1),
}
PRODUCT_REP = (1, 2, 4, 5, 6, 8)
MIXED_REP = (1, 2, 4, 7, 8, 11)
CONE_REP = (1, 2, 4, 9, 10, 15)


@cache
def bracket(left, right):
    """Signed Pauli label of the normalized bracket -i[P_left,P_right]/2."""
    exponent = PHASE[left & 3][right & 3] + PHASE[left >> 2][right >> 2]
    return (0, 1, 0, -1)[exponent % 4], left ^ right


def clean(terms):
    return {term: coefficient for term, coefficient in terms.items() if coefficient}


@cache
def pfaffian(scores):
    """Expand the Pfaffian in ordered draw-label monomials with integer coefficients."""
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
    """Entry of Pf(K) K^-1 by signed skew Pfaffian minors."""
    if row == column:
        return {}
    minor = tuple(score for i, score in enumerate(scores) if i not in (row, column))
    sign = (-1) ** (row + column) * (1 if row < column else -1)
    return {term: sign * value for term, value in pfaffian(minor).items()}


def coupling_entry(scores, retained, omitted):
    """Entry of (Pf(K) K^-1)L, with indices given by Pauli labels."""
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


def duad_labels():
    """Identify Pauli labels with edges on six vertices."""
    pauli_basis = (1, 3, 4, 12)
    duad_basis = (0b000011, 0b000101, 0b011000, 0b101000)
    labels = {}
    for bits in product((0, 1), repeat=4):
        pauli = linear_image(bits, pauli_basis)
        if pauli:
            image = linear_image(bits, duad_basis)
            if image.bit_count() == 4:
                image ^= 0b111111
            labels[pauli] = tuple(i for i in range(6) if (image >> i) & 1)
    return labels


def graph_certificate(edges):
    """Evaluate the classification directly on the associated six-vertex graph."""
    adjacent = {i: set() for i in range(6)}
    for first, second in edges:
        adjacent[first].add(second)
        adjacent[second].add(first)
    remaining = set(adjacent)
    sizes = []
    while remaining:
        frontier = {min(remaining)}
        component = set()
        while frontier:
            component.update(frontier)
            frontier = set().union(*(adjacent[i] for i in frontier)) - component
        remaining.difference_update(component)
        sizes.append(len(component))
    component_sizes = tuple(sorted(sizes))
    if component_sizes in ((1, 1, 4), (2, 4), (3, 3)):
        return "inverse"
    if component_sizes != (6,):
        return "log"

    cycle = set(adjacent)
    while leaves := {i for i in cycle if len(adjacent[i] & cycle) == 1}:
        cycle.difference_update(leaves)
    attached = set(adjacent) - cycle
    has_off_cycle_edge = any(set(edge) <= attached for edge in edges)
    if len(cycle) in (3, 4) and has_off_cycle_edge:
        return "log²"
    if len(cycle) == 4:
        first, second = (next(iter(adjacent[i])) for i in sorted(attached))
        if first != second and second not in adjacent[first]:
            return "log²"
    return "log"


def symplectic_maps():
    """Enumerate maps by the images of a fixed ordered symplectic basis."""
    basis = (1, 3, 4, 12)
    coordinates = {linear_image(bits, basis): bits for bits in product((0, 1), repeat=4)}
    for a, b, c, d in permutations(LABELS, 4):
        if not bracket(a, b)[0] or not bracket(c, d)[0]:
            continue
        if any(bracket(left, right)[0] for left, right in product((a, b), (c, d))):
            continue
        yield tuple(linear_image(coordinates[label], (a, b, c, d)) for label in range(16))


@cache
def orbits():
    maps = tuple(symplectic_maps())
    remaining = set(combinations(LABELS, 6))
    answer = []
    while remaining:
        representative = min(remaining)
        orbit = frozenset(tuple(sorted(transform[label] for label in representative))
                          for transform in maps)
        remaining.difference_update(orbit)
        answer.append((representative, orbit))
    return tuple(answer)


def active_labels(polynomial):
    return sorted({label for term in polynomial for label in term})


def disjoint_linear_pair(polynomial):
    """Find two conditional Gaussian coordinates with disjoint product variances."""
    for left, right in combinations(active_labels(polynomial), 2):
        left_terms = [term for term in polynomial if left in term]
        right_terms = [term for term in polynomial if right in term]
        if len(left_terms) == len(right_terms) == 1:
            if len(set(left_terms[0] + right_terms[0])) == 6:
                return left, right
    return None


def determinant_factor(polynomial):
    """Return the singleton variable and its nondegenerate determinant factor."""
    if len(polynomial) != 2 or len(active_labels(polynomial)) != 5:
        return None
    first, second = polynomial
    overlap = set(first) & set(second)
    if len(overlap) != 1 or len(set(first)) != 3 or len(set(second)) != 3:
        return None
    singleton, = overlap
    return singleton, derivative(polynomial, singleton)


def rotate(polynomial, b, c):
    """Make the integer substitution g_b=x_b+x_c, g_c=x_b-x_c."""
    result = Counter()
    for term, coefficient in polynomial.items():
        possibilities = [
            ((b, 1), (c, 1)) if label == b else
            ((b, 1), (c, -1)) if label == c else ((label, 1),)
            for label in term
        ]
        for choice in product(*possibilities):
            monomial = tuple(sorted(label for label, _ in choice))
            result[monomial] += coefficient * prod(sign for _, sign in choice)
    return clean(result)


def product_faces(scores):
    """Return numerator support on the deepest sheets of the rotated product."""
    omitted = [label for label in LABELS if label not in scores]
    missing = set()
    factors = {3, 7, 12}
    for kept, dropped in product(scores, omitted):
        for term in rotate(coupling_entry(scores, kept, dropped), 3, 7):
            complement = frozenset(factors.difference(term))
            if len(complement) >= 2:
                missing.add(complement)
    return missing


def certificate(scores):
    polynomial = pfaffian(scores)
    if not polynomial:
        return "inverse", "zero Pfaffian"
    if scores == PRODUCT_REP:
        return "log²", "rotated product"
    if determinant_factor(polynomial) is not None:
        return "log²", "singleton times determinant"
    if pair := disjoint_linear_pair(polynomial):
        return "log", f"disjoint linear pair {pair}"
    if scores == MIXED_REP:
        return "log", "mixed linear pair (3, 6)"
    if scores == CONE_REP:
        return "log", "separated plane and cone"
    raise ValueError(f"missing rate certificate for {scores}: {polynomial}")


class PauliOrbitChecks(unittest.TestCase):
    def test_orbit_partition_and_counts(self):
        maps = tuple(symplectic_maps())
        self.assertEqual(len(maps), 720)
        self.assertEqual(len(set(maps)), 720)
        classes = orbits()
        self.assertEqual(len(classes), 21)
        self.assertEqual(sum(len(orbit) for _, orbit in classes), 5005)
        self.assertEqual(len(set().union(*(orbit for _, orbit in classes))), 5005)
        counts = Counter()
        for representative, orbit in classes:
            rate, _ = certificate(representative)
            counts[rate] += len(orbit)
            self.assertEqual(representative, min(orbit))
            for scores in orbit:
                # Essential dimension is the number of active Pauli labels,
                # since distinct partial derivatives have disjoint XOR classes.
                self.assertEqual(len(active_labels(pfaffian(scores))),
                                 len(active_labels(pfaffian(representative))))
        self.assertEqual(counts, SIZES)

    def test_pauli_label_parity_and_harmonicity(self):
        for representative, orbit in orbits():
            for scores in orbit:
                polynomial = pfaffian(scores)
                score_xor = 0
                for score in scores:
                    score_xor ^= score
                laplacian = Counter()
                for term in polynomial:
                    self.assertEqual(term[0] ^ term[1] ^ term[2], score_xor)
                for label in active_labels(polynomial):
                    laplacian.update(derivative(derivative(polynomial, label), label))
                self.assertFalse(clean(laplacian), representative)

    def test_duad_graph_criterion_on_every_set(self):
        duads = duad_labels()
        self.assertEqual(set(duads.values()), set(combinations(range(6), 2)))
        for left, right in combinations(LABELS, 2):
            self.assertEqual(bool(bracket(left, right)[0]),
                             bool(set(duads[left]) & set(duads[right])))
        for representative, orbit in orbits():
            expected, _ = certificate(representative)
            for scores in orbit:
                self.assertEqual(graph_certificate(tuple(duads[label] for label in scores)),
                                 expected, scores)

    def test_five_determinant_crossings(self):
        detected = {}
        for representative, orbit in orbits():
            factored = determinant_factor(pfaffian(representative))
            if factored is None:
                continue
            singleton, determinant = factored
            indices, retained, omitted, expected = DET_WITNESSES[representative]
            draw = dict.fromkeys(indices, 1)
            self.assertEqual(draw.get(singleton, 0), 0)
            self.assertEqual(evaluate(determinant, draw), 0)
            self.assertTrue(any(evaluate(derivative(determinant, label), draw)
                                for label in active_labels(determinant)))
            self.assertIn(retained, representative)
            self.assertNotIn(omitted, representative)
            self.assertEqual(evaluate(coupling_entry(representative, retained, omitted), draw),
                             expected)
            detected[representative] = len(orbit)
        self.assertEqual(set(detected), set(DET_WITNESSES))
        self.assertEqual(sum(detected.values()), 1800)

    def test_three_label_product(self):
        polynomial = pfaffian(PRODUCT_REP)
        self.assertEqual(rotate(polynomial, 3, 7), {(3, 7, 12): 4})
        self.assertEqual(product_faces(PRODUCT_REP), {frozenset((3, 12)), frozenset((7, 12))})
        self.assertEqual(len(dict(orbits())[PRODUCT_REP]), 360)

    def test_bounded_density_certificates(self):
        mixed = pfaffian(MIXED_REP)
        self.assertEqual(mixed, {(3, 12, 12): -1, (3, 15, 15): 1,
                                 (6, 9, 12): -1, (5, 10, 12): 1})
        cone = pfaffian(CONE_REP)
        self.assertEqual(cone, {(3, 3, 11): -1, (11, 11, 11): 1,
                               (11, 13, 13): -1, (11, 14, 14): -1})
        pairs = 0
        for representative, _ in orbits():
            if certificate(representative)[0] != "log":
                continue
            if representative in (MIXED_REP, CONE_REP):
                continue
            polynomial = pfaffian(representative)
            pair = disjoint_linear_pair(polynomial)
            self.assertIsNotNone(pair)
            left, right = (derivative(polynomial, label) for label in pair)
            self.assertEqual(len(left), 1)
            self.assertEqual(len(right), 1)
            self.assertEqual(len(set(next(iter(left)) + next(iter(right)))), 4)
            self.assertTrue(set(pair).isdisjoint(next(iter(left)) + next(iter(right))))
            pairs += 1
        self.assertEqual(pairs, 10)


def monomial_text(polynomial):
    terms = []
    for term, coefficient in sorted(polynomial.items()):
        labels = " ".join(map(str, term))
        terms.append(f"{coefficient:+d}[{labels}]")
    return " ".join(terms) if terms else "0"


def print_examples():
    print("Retained labels | Orbit size | Essential dimension | Rate | Certificate | Pfaffian")
    for scores, orbit in orbits():
        polynomial = pfaffian(scores)
        rate, witness = certificate(scores)
        print(f"{scores} | {len(orbit)} | {len(active_labels(polynomial))} | "
              f"{rate} | {witness} | {monomial_text(polynomial)}")
    print("\nDeterminant crossings (listed draw coordinates = 1, others = 0)")
    print("Retained labels | Draw coordinates | Numerator entry | Integer value")
    for scores, (indices, retained, omitted, value) in DET_WITNESSES.items():
        print(f"{scores} | {indices} | ({retained}, {omitted}) | {value:+d}")
    print("\nTotal across 5,005 sets:", SIZES)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--examples", action="store_true")
    args = parser.parse_args()
    if args.examples:
        print_examples()
    else:
        unittest.main(argv=[__file__], verbosity=2)
