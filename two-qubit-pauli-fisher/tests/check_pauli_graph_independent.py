#!/usr/bin/env python3
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Independent exact sign, rank, and graph checks for two-qubit Pauli scores."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations
from math import prod
import unittest

import check_pauli_fisher_orbits as reference


def pauli_action(label, state):
    """Return the image basis state and its phase exponent modulo four."""
    image = state
    phase = 0
    for qubit in range(2):
        digit = (label >> (2 * qubit)) & 3
        bit = (state >> qubit) & 1
        if digit in (1, 2):
            image ^= 1 << qubit
        if digit == 2:
            phase += 1 + 2 * bit
        elif digit == 3:
            phase += 2 * bit
    return image, phase % 4


@cache
def action_bracket(left, right):
    """Compute the sign directly from computational-basis actions."""
    signs = set()
    for state in range(4):
        middle_right, phase_right = pauli_action(right, state)
        middle_left, phase_left = pauli_action(left, state)
        first, first_phase = pauli_action(left, middle_right)
        second, second_phase = pauli_action(right, middle_left)
        canonical, canonical_phase = pauli_action(left ^ right, state)
        if first != second or first != canonical:
            raise AssertionError((left, right, state))
        first_power = (first_phase + phase_right - canonical_phase) % 4
        second_power = (second_phase + phase_left - canonical_phase) % 4
        signs.add(((0, 1, 0, -1)[first_power] -
                   (0, 1, 0, -1)[second_power]) // 2)
    if len(signs) != 1:
        raise AssertionError((left, right))
    return signs.pop(), left ^ right


@cache
def matching_terms(size):
    """Enumerate ordered pair representatives and their permutation signs."""
    terms = []
    for order in permutations(range(size)):
        pairs = tuple(zip(order[::2], order[1::2]))
        if any(left > right for left, right in pairs):
            continue
        if any(left[0] > right[0] for left, right in zip(pairs, pairs[1:])):
            continue
        inversions = sum(left > right for left, right in combinations(order, 2))
        terms.append(((-1) ** inversions, pairs))
    return terms


@cache
def matching_pfaffian(scores):
    coefficients = Counter()
    for sign, pairs in matching_terms(len(scores)):
        brackets = [action_bracket(scores[left], scores[right])
                    for left, right in pairs]
        coefficient = sign * prod(sign for sign, _ in brackets)
        coefficients[tuple(sorted(label for _, label in brackets))] += coefficient
    return {term: value for term, value in coefficients.items() if value}


def evaluate(polynomial, draw):
    return sum(value * prod(draw.get(label, 0) for label in term)
               for term, value in polynomial.items())


def crossed_adjugate(scores, retained, omitted, draw):
    """Evaluate an entry of the signed Pfaffian adjugate times the cross block."""
    row = scores.index(retained)
    result = 0
    for column, middle in enumerate(scores):
        if row == column:
            continue
        minor = tuple(score for index, score in enumerate(scores)
                      if index not in (row, column))
        sign, label = action_bracket(middle, omitted)
        cofactor_sign = (-1) ** (row + column) * (1 if row < column else -1)
        result += (cofactor_sign * evaluate(matching_pfaffian(minor), draw)
                   * sign * draw.get(label, 0))
    return result


def read_duads():
    """Decode a Pauli label by its four pairings against one symplectic frame."""
    pauli_frame = (1, 3, 4, 12)
    edge_frame = ({0, 1}, {0, 2}, {3, 4}, {3, 5})
    edges = {tuple(len(set(edge) & frame) % 2 for frame in edge_frame): edge
             for edge in combinations(range(6), 2)}
    return {label: edges[tuple(int(bool(action_bracket(label, frame)[0]))
                               for frame in pauli_frame)]
            for label in range(1, 16)}


def components(edges):
    partition = [{vertex} for vertex in range(6)]
    for left, right in edges:
        left_part = next(part for part in partition if left in part)
        right_part = next(part for part in partition if right in part)
        if left_part is not right_part:
            partition.remove(left_part)
            partition.remove(right_part)
            partition.append(left_part | right_part)
    return tuple(sorted(map(len, partition)))


def graph_rate(edges):
    """Read the rate from components and non-bridge edges."""
    sizes = components(edges)
    if sizes in {(1, 1, 4), (2, 4), (3, 3)}:
        return "inverse"
    if sizes != (6,):
        return "log"

    edge_set = set(edges)
    cycle_edges = {edge for edge in edge_set if components(edge_set - {edge}) == (6,)}
    cycle_vertices = {vertex for edge in cycle_edges for vertex in edge}
    outside = set(range(6)) - cycle_vertices
    if len(cycle_edges) in (3, 4) and any(set(edge) <= outside for edge in edge_set):
        return "log²"
    if len(cycle_edges) == 4:
        parents = {vertex for edge in edge_set if set(edge) & outside
                   for vertex in edge if vertex in cycle_vertices}
        if len(parents) == 2 and tuple(sorted(parents)) not in cycle_edges:
            return "log²"
    return "log"


class PauliIndependentChecks(unittest.TestCase):
    def test_signed_brackets_and_all_pfaffians(self):
        for left in range(16):
            for right in range(16):
                self.assertEqual(action_bracket(left, right),
                                 reference.bracket(left, right))
        for scores in combinations(range(1, 16), 6):
            self.assertEqual(matching_pfaffian(scores), reference.pfaffian(scores))

    def test_singular_rank_and_crossing_witnesses(self):
        count = 0
        for scores in combinations(range(1, 16), 6):
            if not matching_pfaffian(scores):
                self.assertTrue(any(matching_pfaffian(minor)
                                    for minor in combinations(scores, 4)))
                count += 1
        self.assertEqual(count, 115)
        witnesses = (
            ((1, 2, 3, 4, 5, 6), (3, 8), 3, 12, 1),
            ((1, 2, 3, 4, 8, 12), (1, 4, 6), 4, 7, -1),
            ((1, 2, 3, 5, 6, 7), (1, 8), 1, 13, 1),
        )
        for scores, labels, retained, omitted, value in witnesses:
            draw = dict.fromkeys(labels, 1)
            self.assertEqual(crossed_adjugate(scores, retained, omitted, draw), value)
        for scores, (labels, retained, omitted, value) in reference.DET_WITNESSES.items():
            draw = dict.fromkeys(labels, 1)
            self.assertEqual(evaluate(matching_pfaffian(scores), draw), 0)
            self.assertEqual(crossed_adjugate(scores, retained, omitted, draw), value)

    def test_graph_rule_in_duad_coordinates(self):
        duads = read_duads()
        self.assertEqual(len(set(duads.values())), 15)
        rates = {scores: reference.certificate(rep)[0]
                 for rep, orbit in reference.orbits() for scores in orbit}
        found = Counter()
        for scores in combinations(range(1, 16), 6):
            rate = graph_rate(tuple(duads[label] for label in scores))
            self.assertEqual(rate, rates[scores], scores)
            found[rate] += 1
        self.assertEqual(found, {"inverse": 115, "log": 2730, "log²": 2160})


if __name__ == "__main__":
    unittest.main(verbosity=2)
