#!/usr/bin/env python3
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Independent exact Pauli sign, graph-orbit, and Fisher certificate checks."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations
from math import comb
import unittest

import check_ten_scores as reference

LABELS = tuple(range(1, 16))
AXES = (
    ((1, 0), (0, 1)),
    ((0, 1), (1, 0)),
    ((0, -1j), (1j, 0)),
    ((1, 0), (0, -1)),
)
VERTICES = tuple(range(6))
DUADS = tuple(combinations(VERTICES, 2))


def tensor(label):
    first, second = AXES[label >> 2], AXES[label & 3]
    return tuple(tuple(first[i // 2][j // 2] * second[i % 2][j % 2]
                       for j in range(4)) for i in range(4))


PAULIS = tuple(tensor(label) for label in range(16))


def matmul(left, right):
    return tuple(tuple(sum(left[i][k] * right[k][j] for k in range(len(right)))
                       for j in range(len(right[0]))) for i in range(len(left)))


@cache
def tensor_bracket(left, right):
    """Evaluate the normalized Hermitian commutator via 4×4 matrices."""
    forward = matmul(PAULIS[left], PAULIS[right])
    reverse = matmul(PAULIS[right], PAULIS[left])
    commutator = tuple(tuple(-0.5j * (a - b) for a, b in zip(row_a, row_b))
                       for row_a, row_b in zip(forward, reverse))
    if all(value == 0 for row in commutator for value in row):
        return 0, left ^ right
    for output, matrix in enumerate(PAULIS):
        pairing = sum(commutator[i][j] * matrix[j][i]
                      for i in range(4) for j in range(4)) / 4
        if pairing:
            assert pairing in (-1, 1)
            sign = int(pairing.real)
            assert all(commutator[i][j] == sign * matrix[i][j]
                       for i in range(4) for j in range(4))
            return sign, output
    raise AssertionError("A nonzero commutator must have a Pauli label")


@cache
def matching_patterns(indices):
    """List matchings by pairing the last position, with crossing parity."""
    if not indices:
        return (((), 1),)
    end = indices[-1]
    output = []
    for start in indices[:-1]:
        rest = tuple(index for index in indices[:-1] if index != start)
        for edges, sign in matching_patterns(rest):
            # Each edge with one endpoint on either side of start crosses
            # the newly appended edge (start, end).
            crossings = sum(left < start < right for left, right in edges)
            output.append((edges + ((start, end),), sign * (-1) ** crossings))
    return tuple(output)


@cache
def matching_pfaffian(scores):
    n = len(scores)
    brackets = {(i, j): tensor_bracket(scores[i], scores[j])
                for i, j in combinations(range(n), 2)}
    coefficients = Counter()
    for edges, parity in matching_patterns(tuple(range(n))):
        monomial = []
        for edge in edges:
            sign, output = brackets[edge]
            if not sign:
                break
            parity *= sign
            monomial.append(output)
        else:
            coefficients[tuple(sorted(monomial))] += parity
    return {monomial: value for monomial, value in coefficients.items() if value}


def graph_labels():
    """Decode duads by symplectic pairings to four fixed frame vectors."""
    basis = (1, 3, 4, 12)
    basis_edges = ((0, 1), (0, 2), (3, 4), (3, 5))
    edges_by_signature = {tuple(len(set(edge) & set(other)) % 2 for other in basis_edges): edge
                          for edge in DUADS}
    return {
        label: edges_by_signature[tuple(bool(tensor_bracket(label, other)[0])
                                       for other in basis)]
        for label in LABELS
    }


def graph_orbits(cardinality, edge_labels):
    edge_to_label = {edge: label for label, edge in edge_labels.items()}
    maps = tuple({
        label: edge_to_label[tuple(sorted((order[u], order[v])))]
        for label, (u, v) in edge_labels.items()
    } for order in permutations(VERTICES))
    remaining = set(combinations(LABELS, cardinality))
    output = []
    while remaining:
        representative = min(remaining)
        equivalents = {
            tuple(sorted(action[label] for label in representative)) for action in maps
        }
        assert equivalents <= remaining
        remaining.difference_update(equivalents)
        output.append((representative, len(equivalents)))
    return tuple(output)


def components(edges):
    groups = []
    not_visited = set(VERTICES)
    while not_visited:
        group = {not_visited.pop()}
        while True:
            adjacent = {v for edge in edges if group.intersection(edge) for v in edge}
            new = adjacent - group
            if not new:
                break
            group.update(new)
            not_visited.difference_update(new)
        groups.append((len(group), sum(set(edge) <= group for edge in edges)))
    return sorted(groups)


def ten_graph_rate(scores, edge_labels):
    missing = {edge_labels[label] for label in LABELS if label not in scores}
    degrees = sorted(sum(vertex in edge for edge in missing) for vertex in VERTICES)
    if degrees == [1, 1, 1, 1, 1, 5]:
        return "inverse"
    if components(missing) == [(3, 2), (3, 3)]:
        return "log²"
    return "log"


def rank(matrix):
    """Exact row reduction over rational numbers."""
    matrix = [[Fraction(value) for value in row] for row in matrix]
    pivot_row = 0
    for column in range(len(matrix[0])):
        pivot = next((row for row in range(pivot_row, len(matrix)) if matrix[row][column]), None)
        if pivot is None:
            continue
        matrix[pivot_row], matrix[pivot] = matrix[pivot], matrix[pivot_row]
        scale = matrix[pivot_row][column]
        for row in range(pivot_row + 1, len(matrix)):
            ratio = matrix[row][column] / scale
            if ratio:
                matrix[row] = [a - ratio * b for a, b in zip(matrix[row], matrix[pivot_row])]
        pivot_row += 1
        if pivot_row == len(matrix):
            break
    return pivot_row


def skew_draw(rows, columns, draw):
    return [[sign * draw.get(output, 0) for right in columns
             for sign, output in (tensor_bracket(left, right),)]
            for left in rows]


def pf_value(polynomial, draw):
    value = 0
    for monomial, coefficient in polynomial.items():
        term = coefficient
        for label in monomial:
            term *= draw.get(label, 0)
        value += term
    return value


def derivative_value(polynomial, label, draw):
    """Evaluate a derivative by deleting each occurrence of its label."""
    return sum(pf_value({monomial[:index] + monomial[index + 1:]: coefficient}, draw)
               for monomial, coefficient in polynomial.items()
               for index, factor in enumerate(monomial) if factor == label)


def polynomial_product(left, right):
    result = Counter()
    for first, a in left.items():
        for second, b in right.items():
            result[tuple(sorted(first + second))] += a * b
    return {monomial: value for monomial, value in result.items() if value}


def pinned_cofactor_entry(scores, retained_label, omitted_label, draw):
    """Use the matching expansion of an augmented matrix for the N entry."""
    row = scores.index(retained_label)
    n = len(scores)
    k = skew_draw(scores, scores, draw)
    coupling = [entry[0] for entry in skew_draw(scores, (omitted_label,), draw)]
    # The last two columns are L and e_row, respectively.
    augmented = [entry + [coupling[i], int(i == row)] for i, entry in enumerate(k)]
    augmented += [[-value for value in coupling] + [0, 0],
                  [-int(i == row) for i in range(n)] + [0, 0]]
    value = 0
    for edges, sign in matching_patterns(tuple(range(n + 2))):
        term = sign
        for left, right in edges:
            term *= augmented[left][right]
            if not term:
                break
        value += term
    # Pf([K,L,e; -Lᵀ,0,0; -eᵀ,0,0]) = Pf(K) (LᵀK⁻¹e).
    return -value


def quadratic_rank(polynomial):
    matrix = [[0] * len(LABELS) for _ in LABELS]
    for (left, right), coefficient in polynomial.items():
        matrix[left - 1][right - 1] += coefficient
        matrix[right - 1][left - 1] += coefficient
    return rank(matrix)


def low_rate(scores):
    polynomial = matching_pfaffian(scores)
    if not polynomial:
        return "inverse"
    if len(scores) == 2:
        return "log"
    form_rank = quadratic_rank(polynomial)
    if form_rank >= 3:
        return "log"
    assert form_rank == 2
    # The checked rank-two polynomials span exactly two noise axes,
    # so their common zero crossing sets those coordinates to zero.
    active = {label for monomial in polynomial for label in monomial}
    assert len(active) == 2
    other_bracket = any(sign and output not in active for left, right in combinations(scores, 2)
                        for sign, output in (tensor_bracket(left, right),))
    return "log²" if other_bracket else "log"


class IndependentPauliChecks(unittest.TestCase):
    def test_tensor_brackets_and_all_ten_pfaffians(self):
        for left, right in combinations(range(16), 2):
            self.assertEqual(tensor_bracket(left, right), reference.bracket(left, right))
        for scores in combinations(LABELS, 10):
            self.assertEqual(matching_pfaffian(scores), reference.pfaffian(scores))

    def test_ten_graph_partition_and_rate_counts(self):
        edge_labels = graph_labels()
        rows = graph_orbits(10, edge_labels)
        self.assertEqual({reference.render(scores): size for scores, size in rows},
                         reference.ORBIT_SIZES)
        totals, class_counts = Counter(), Counter()
        for scores in combinations(LABELS, 10):
            rate = ten_graph_rate(scores, edge_labels)
            totals[rate] += 1
            self.assertEqual(rate == "inverse", not bool(matching_pfaffian(scores)))
        for scores, _ in rows:
            rate = ten_graph_rate(scores, edge_labels)
            class_counts[rate] += 1
            expected = ("inverse" if not matching_pfaffian(scores)
                        else "log²" if reference.render(scores) == reference.DOUBLE_LOG else "log")
            self.assertEqual(rate, expected)
        self.assertEqual(totals, {"log": 2937, "log²": 60, "inverse": 6})
        self.assertEqual(class_counts, {"log": 13, "log²": 1, "inverse": 1})

    def test_exact_rank_and_coupling_at_transverse_crossing(self):
        draw = {1: 1, 7: 1, 13: 1}
        scores = reference.labels("12345689af")
        omitted = tuple(label for label in LABELS if label not in scores)
        quadratic = {(3, 3): 1, (13, 13): 1, (14, 14): 1,
                     (7, 7): -1, (11, 11): -1, (12, 12): -1}
        cubic = {(1, 12, 14): 1, (7, 10, 14): 1, (5, 11, 13): -1,
                 (6, 11, 14): -1, (2, 12, 13): -1, (7, 9, 13): 1}
        self.assertEqual(matching_pfaffian(scores), {
            monomial: -value for monomial, value in polynomial_product(quadratic, cubic).items()
        })
        self.assertEqual((pf_value(quadratic, draw), pf_value(cubic, draw)), (0, 0))
        jacobian = [[derivative_value(factor, label, draw) for label in (13, 9)]
                    for factor in (quadratic, cubic)]
        self.assertEqual(jacobian, [[2, 0], [0, 1]])
        self.assertEqual(rank(skew_draw(scores, scores, draw)), 8)
        self.assertEqual(rank(skew_draw(scores, scores + omitted, draw)), 10)
        self.assertEqual(pinned_cofactor_entry(scores, 5, 11, draw), 1)

    def test_zero_pfaffian_generic_rank_for_all_six_complements(self):
        for scores in combinations(LABELS, 10):
            if not matching_pfaffian(scores):
                self.assertTrue(any(matching_pfaffian(minor) for minor in combinations(scores, 8)))

    def test_all_two_and_four_score_rates(self):
        edge_labels = graph_labels()
        expected = {2: {"log": 60, "inverse": 45},
                    4: {"log": 345, "log²": 720, "inverse": 300}}
        for cardinality in (2, 4):
            totals = Counter(low_rate(scores) for scores in combinations(LABELS, cardinality))
            self.assertEqual(totals, expected[cardinality])
            self.assertEqual(sum(totals.values()), comb(15, cardinality))
            for scores, _ in graph_orbits(cardinality, edge_labels):
                self.assertEqual(matching_pfaffian(scores), reference.pfaffian(scores))

    def test_critical_twelve_score_orbits(self):
        rows = graph_orbits(12, graph_labels())
        self.assertEqual(sum(size for _, size in rows), 455)
        for scores, _ in rows:
            self.assertTrue(matching_pfaffian(scores))


def print_examples():
    edge_labels = graph_labels()
    for cardinality in (2, 4, 10):
        print(f"{cardinality} retained scores: representative | orbit size | rate")
        totals = Counter()
        for scores, count in graph_orbits(cardinality, edge_labels):
            rate = ten_graph_rate(scores, edge_labels) if cardinality == 10 else low_rate(scores)
            print(reference.render(scores), count, rate, sep=" | ")
            totals[rate] += count
        print(dict(totals))
    print("Exact rank-eight crossing: g1=g7=g13=1, N_(5,11)=1, rank([K L])=10.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--examples", action="store_true")
    args = parser.parse_args()
    if args.examples:
        print_examples()
    else:
        unittest.main(argv=[__file__], verbosity=2)
