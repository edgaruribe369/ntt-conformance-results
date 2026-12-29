#!/usr/bin/env python3
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact enumeration of two-qubit, six-score Pauli Pfaffian polynomials."""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
import unittest

import numpy as np


# Digits encode I, X, Y, Z. Entries are powers of i in the Pauli product.
PHASE_EXPONENT = (
    (0, 0, 0, 0),
    (0, 0, 1, 3),
    (0, 3, 0, 1),
    (0, 1, 3, 0),
)


@lru_cache(maxsize=None)
def bracket(left, right):
    """Coefficient and label of -i[P_left,P_right]/2."""
    label = left ^ right
    phase = 0
    while left or right:
        phase += PHASE_EXPONENT[left & 3][right & 3]
        left >>= 2
        right >>= 2
    return {1: (1, label), 3: (-1, label)}.get(phase % 4, (0, label))


@lru_cache(maxsize=None)
def matchings(indices):
    """Return (sign, pairs) using Pfaffian expansion in the first row."""
    if not indices:
        return ((1, ()),)
    first = indices[0]
    result = []
    for position, second in enumerate(indices[1:]):
        rest = indices[1:position + 1] + indices[position + 2:]
        row_sign = (-1) ** position
        for sub_sign, pairs in matchings(rest):
            result.append((row_sign * sub_sign, ((first, second),) + pairs))
    return tuple(result)


def pfaffian(scores):
    """Return the integer coefficient map, keyed by sorted variable labels."""
    coefficients = Counter()
    for sign, pairs in matchings(tuple(range(len(scores)))):
        labels = []
        for i, j in pairs:
            factor, label = bracket(scores[i], scores[j])
            sign *= factor
            labels.append(label)
        coefficients[tuple(sorted(labels))] += sign
    return {term: value for term, value in coefficients.items() if value}


def laplacian(polynomial):
    result = Counter()
    for term, coefficient in polynomial.items():
        for label, count in Counter(term).items():
            if count >= 2:
                remainder = list(term)
                remainder.remove(label)
                remainder.remove(label)
                result[tuple(remainder)] += coefficient * count * (count - 1)
    return {term: value for term, value in result.items() if value}


def active_labels(polynomial):
    return set().union(*map(set, polynomial))


def label_xor(labels):
    result = 0
    for label in labels:
        result ^= label
    return result


def basis_action(label, state, qubits):
    """Apply a tensor Pauli to a computational basis vector exactly."""
    target = state
    phase = 1
    for index in range(qubits):
        operator = (label >> (2 * index)) & 3
        bit = (state >> index) & 1
        if operator in (1, 2):
            target ^= 1 << index
        if operator == 2:
            phase *= 1j * (-1) ** bit
        elif operator == 3:
            phase *= (-1) ** bit
    return target, phase


def enumerate_two_qubits():
    for scores in combinations(range(1, 16), 6):
        yield scores, pfaffian(scores)


def local_label(operator, qubit):
    return operator << (2 * qubit)


def pauli_chain(pairs):
    """Retain an alternating path, using consecutive qubits for X strings."""
    scores = [local_label(1, 0), local_label(3, 0)]
    for qubit in range(1, pairs):
        adjacent_x = local_label(1, qubit - 1) ^ local_label(1, qubit)
        scores.extend((adjacent_x, local_label(3, qubit)))
    return tuple(scores)


def chain_draw(scores, t):
    """Choose signed Gaussian coordinates giving alternating t and 1 links."""
    draw = {}
    for index, (left, right) in enumerate(zip(scores, scores[1:])):
        sign, label = bracket(left, right)
        draw[label] = sign * (t if index % 2 == 0 else 1)
    pairs = len(scores) // 2
    draw[local_label(3, 0) ^ local_label(3, pairs - 1)] = 1
    return draw


def skew_entry(left, right, draw):
    sign, label = bracket(left, right)
    return 2 * sign * draw.get(label, 0)


def scored_skew(scores, draw):
    return np.array([[skew_entry(left, right, draw) for right in scores] for left in scores])


class PauliCubicChecks(unittest.TestCase):
    def test_brackets_against_computational_basis_action(self):
        for left, right in product(range(16), repeat=2):
            coefficient, label = bracket(left, right)
            for state in range(4):
                first, p = basis_action(right, state, 2)
                lr, q = basis_action(left, first, 2)
                first, r = basis_action(left, state, 2)
                rl, s = basis_action(right, first, 2)
                target, u = basis_action(label, state, 2)
                self.assertEqual(lr, target)
                self.assertEqual(rl, target)
                self.assertEqual(-1j * (p * q - r * s) / 2, coefficient * u)

    def test_jacobi_contraction_on_every_pauli_quadruple(self):
        def coefficient_pairing(pair1, pair2):
            sign1, label1 = bracket(*pair1)
            sign2, label2 = bracket(*pair2)
            return sign1 * sign2 if label1 == label2 else 0

        for a, b, c, d in combinations(range(1, 16), 4):
            contraction = (coefficient_pairing((a, b), (c, d))
                           - coefficient_pairing((a, c), (b, d))
                           + coefficient_pairing((a, d), (b, c)))
            self.assertEqual(contraction, 0)

    def test_known_four_by_four_pfaffian_and_pairing_count(self):
        self.assertEqual(
            matchings((0, 1, 2, 3)),
            ((1, ((0, 1), (2, 3))), (-1, ((0, 2), (1, 3))), (1, ((0, 3), (1, 2)))),
        )
        self.assertEqual(len(matchings(tuple(range(6)))), 15)

    def test_all_two_qubit_cubics(self):
        histogram = Counter()
        for scores, polynomial in enumerate_two_qubits():
            support = active_labels(polynomial)
            histogram[len(support)] += 1
            self.assertEqual(laplacian(polynomial), {})
            self.assertTrue(all(label_xor(term) == label_xor(scores) for term in polynomial))
            if polynomial:
                self.assertGreaterEqual(len(support), 3)
            for term in polynomial:
                if len(set(term)) == 1:
                    u = term[0]
                    cross = {
                        t[1] if t[0] == u else t[0]
                        for t in polynomial
                        if t.count(u) == 1 and len(set(t)) == 2
                    }
                    self.assertEqual(len({min(v, v ^ u) for v in cross}), 3)
        self.assertEqual(sum(histogram.values()), 5005)
        self.assertEqual(histogram, {0: 115, 3: 360, 4: 60, 5: 1800, 6: 900,
                                     7: 540, 8: 450, 9: 720, 11: 60})


class PauliChainChecks(unittest.TestCase):
    def test_chain_graph_product_and_endpoint_coupling(self):
        for pairs in (2, 3, 4):
            scores = pauli_chain(pairs)
            edges = [
                (i, j, bracket(left, right)[1])
                for i, left in enumerate(scores)
                for j, right in enumerate(scores)
                if i < j and bracket(left, right)[0]
            ]
            self.assertEqual([(i, j) for i, j, _ in edges],
                             [(i, i + 1) for i in range(2 * pairs - 1)])
            self.assertEqual(len({label for _, _, label in edges}), 2 * pairs - 1)
            odd_links = tuple(sorted(label for _, _, label in edges[::2]))
            self.assertEqual(set(pfaffian(scores)), {odd_links})
            self.assertEqual(abs(pfaffian(scores)[odd_links]), 1)

            draw = chain_draw(scores, 0)
            frequencies = np.linalg.svd(scored_skew(scores, draw), compute_uv=False)
            np.testing.assert_allclose(frequencies, [2] * (2 * pairs - 2) + [0, 0])
            omitted = local_label(2, 0) ^ local_label(3, pairs - 1)
            self.assertNotIn(omitted, scores)
            self.assertEqual(abs(skew_entry(scores[0], omitted, draw)), 2)

    def test_chain_soft_frequency(self):
        t = 0.0125
        for pairs in (2, 3, 4):
            scores = pauli_chain(pairs)
            frequencies = np.linalg.svd(scored_skew(scores, chain_draw(scores, t)),
                                        compute_uv=False)
            self.assertAlmostEqual(np.prod(frequencies[::2]), (2 * t) ** pairs, places=12)
            self.assertAlmostEqual(frequencies[-1] / t**pairs, 2, places=3)

    def test_rank_four_two_pair_and_chain_crossings(self):
        # At the simultaneous crossing, disjoint Pauli pairs have no hard block.
        pairs = tuple(local_label(op, qubit) for qubit in (0, 1) for op in (1, 3))
        a, b = local_label(2, 0), local_label(2, 1)
        draw = {label: label for label in range(1, 16) if label not in (a, b)}
        self.assertEqual(set(pfaffian(pairs)), {tuple(sorted((a, b)))})
        np.testing.assert_equal(scored_skew(pairs, draw), np.zeros((4, 4)))
        chain = pauli_chain(2)
        frequencies = np.linalg.svd(scored_skew(chain, chain_draw(chain, 0)), compute_uv=False)
        np.testing.assert_allclose(frequencies, [2, 2, 0, 0])


def show_scan():
    histogram = Counter()
    first = {}
    for scores, polynomial in enumerate_two_qubits():
        n = len(active_labels(polynomial))
        histogram[n] += 1
        first.setdefault(n, (scores, polynomial))
    print("active labels | count")
    for n, count in sorted(histogram.items()):
        print(f"{n:13d} | {count:5d}")
    scores, polynomial = first[3]
    print(f"First 3-active case, score label integers: {scores}")
    print(f"Normalized Pfaffian, labels by monomial: {polynomial}")
    print("Three-qubit chain, t | smallest frequency | frequency / t^3")
    scores = pauli_chain(3)
    for t in (0.2, 0.05, 0.0125):
        frequencies = np.linalg.svd(scored_skew(scores, chain_draw(scores, t)),
                                    compute_uv=False)
        print(f"{t:7.4f} | {frequencies[-1]:18.10g} | {frequencies[-1]/t**3:16.10f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--examples", action="store_true")
    options = parser.parse_args()
    if options.examples:
        show_scan()
    else:
        unittest.main(argv=[__file__], verbosity=2)
