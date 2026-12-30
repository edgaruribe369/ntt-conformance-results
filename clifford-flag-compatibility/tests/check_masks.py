"""Independent exact parent checks and a finite check of the three-mask support."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from itertools import combinations, product
from math import sqrt
from unittest import TestCase, main


GAMMAS = ('XI', 'YI', 'ZX', 'ZY', 'ZZ')
IDENTITY = 'II'
PAULI_PRODUCT = {
    ('X', 'Y'): (1, 'Z'), ('Y', 'Z'): (1, 'X'), ('Z', 'X'): (1, 'Y'),
    ('Y', 'X'): (3, 'Z'), ('Z', 'Y'): (3, 'X'), ('X', 'Z'): (3, 'Y'),
}


def multiply_words(first, second):
    phase = 0
    parts = []
    for a, b in zip(first, second):
        if a == 'I':
            parts.append(b)
        elif b == 'I':
            parts.append(a)
        elif a == b:
            parts.append('I')
        else:
            local_phase, term = PAULI_PRODUCT[a, b]
            phase += local_phase
            parts.append(term)
    return phase % 4, ''.join(parts)


def sum_terms(target, terms):
    for word, weight in terms.items():
        target[word] = target.get(word, F(0)) + weight


def select_nonzero(terms):
    return {word: weight for word, weight in terms.items() if weight}


def exact_parent(mask_weights, expected_activity, expected_visibility):
    """Accumulate Pauli-basis effects and verify exact marginals and positivity."""
    marginals = [{'+': {}, '-': {}, '*': {}} for _ in expected_activity]
    total = {}
    for mask, mass, vector in mask_weights:
        # Anticommutation makes the eigenvalues of the traceless term ±||vector||.
        assert sum(value ** 2 for value in vector) <= mass ** 2
        divisor = 2 ** len(mask)
        for signs in product((1, -1), repeat=len(mask)):
            effect = {IDENTITY: mass / divisor}
            slots = dict(zip(mask, zip(signs, vector)))
            for setting, (sign, coefficient) in slots.items():
                effect[GAMMAS[setting]] = sign * coefficient / divisor
            sum_terms(total, effect)
            for setting, marginal in enumerate(marginals):
                outcome = '*'
                if setting in slots:
                    outcome = '+' if slots[setting][0] > 0 else '-'
                sum_terms(marginal[outcome], effect)
    assert select_nonzero(total) == {IDENTITY: F(1)}
    for index, (activity, visibility) in enumerate(zip(expected_activity, expected_visibility)):
        expected = ({IDENTITY: activity / 2, GAMMAS[index]: visibility / 2},
                    {IDENTITY: activity / 2, GAMMAS[index]: -visibility / 2},
                    {IDENTITY: 1 - activity})
        for outcome, terms in zip('+-*', expected):
            assert select_nonzero(marginals[index][outcome]) == select_nonzero(terms)


def invert_basis(matrix):
    """Return the exact inverse for a square mask-constraint matrix, if invertible."""
    size = len(matrix)
    rows = [[F(x) for x in row] + [F(i == j) for j in range(size)]
            for i, row in enumerate(matrix)]
    for i in range(size):
        pivot = next((k for k in range(i, size) if rows[k][i]), None)
        if pivot is None:
            return None
        rows[i], rows[pivot] = rows[pivot], rows[i]
        divisor = rows[i][i]
        rows[i] = [value / divisor for value in rows[i]]
        for j in range(size):
            if j != i:
                factor = rows[j][i]
                rows[j] = [a - factor * b for a, b in zip(rows[j], rows[i])]
    return [row[size:] for row in rows]


def triple_support(activity, weights):
    total = sum(activity)
    separate = sum(a * w for a, w in zip(activity, weights))
    if total <= 1:
        return separate
    pairs = tuple(combinations(range(3), 2))
    if total >= 2:
        return ((total - 2) * sqrt(sum(x * x for x in weights))
                + sum((1 - activity[3 - i - j]) * sqrt(weights[i] ** 2 + weights[j] ** 2)
                      for i, j in pairs))
    overlap = total - 1
    mandatory = [max(0, overlap - activity[3 - i - j]) for i, j in pairs]
    costs = [weights[i] + weights[j] - sqrt(weights[i] ** 2 + weights[j] ** 2)
             for i, j in pairs]
    return (separate - sum(c * u for c, u in zip(costs, mandatory))
            - min(costs) * (overlap - sum(mandatory)))


class MaskChecks(TestCase):
    def test_pauli_family_anticommutes_exactly(self):
        for gamma in GAMMAS:
            self.assertEqual(multiply_words(gamma, gamma), (0, IDENTITY))
        for first, second in combinations(GAMMAS, 2):
            phase, word = multiply_words(first, second)
            self.assertEqual(multiply_words(second, first), ((phase + 2) % 4, word))

    def test_common_activity_rational_parent_and_threshold(self):
        masks = [(indices, F(1, 5), (F(1, 10),) * 4)
                 for indices in combinations(range(5), 4)]
        exact_parent(masks, (F(4, 5),) * 5, (F(2, 5),) * 5)
        # Supporting line of sqrt at k=4 certifies E sqrt(K) <= 2 when E K=4.
        for cardinality in range(6):
            affine_majorant = F(2) + F(cardinality - 4, 4)
            self.assertGreaterEqual(affine_majorant ** 2, cardinality)
        self.assertEqual(sum(mass * len(indices) for indices, mass, _ in masks), 4)

    def test_asymmetric_parent_forces_nonnested_masks(self):
        weights = (3, 1, 2, 2)
        activity = (F(1, 2),) * 4
        visibility = (F(1, 2), F(1, 6), F(1, 3), F(1, 3))
        masks = [((0,), F(1, 2), (F(1, 2),)),
                 ((1, 2, 3), F(1, 2), (F(1, 6), F(1, 3), F(1, 3)))]
        exact_parent(masks, activity, visibility)
        self.assertEqual(sum(w * e for w, e in zip(weights, visibility)), 3)
        mean_squared_load = sum(w ** 2 * r for w, r in zip(weights, activity))
        self.assertEqual(mean_squared_load, 9)
        all_masks = (indices for k in range(5) for indices in combinations(range(4), k))
        self.assertEqual([indices for indices in all_masks if sum(weights[i] ** 2 for i in indices) == 9],
                         [(0,), (1, 2, 3)])

    def test_asymmetric_two_setting_rational_boundary(self):
        activity = (F(3, 4), F(2, 3))
        visibility = (F(7, 12), F(7, 12))
        overlap = sum(activity) - 1
        masks = [((0,), F(1, 3), (F(1, 3),)),
                 ((1,), F(1, 4), (F(1, 4),)),
                 ((0, 1), overlap, (F(1, 4), F(1, 3)))]
        exact_parent(masks, activity, visibility)
        self.assertEqual(sum((e - r + overlap) ** 2 for r, e in zip(activity, visibility)),
                         overlap ** 2)

    def test_three_setting_closed_support_against_all_linear_program_vertices(self):
        masks = tuple(bits for bits in product((0, 1), repeat=3))
        bases = []
        for basis in combinations(range(8), 4):
            columns = [(1,) + masks[j] for j in basis]
            inverse = invert_basis(list(zip(*columns)))
            if inverse is not None:
                bases.append((basis, inverse))
        directions = ((1, 1, 1), (3, 4, 0), (1, 4, 5), (5, 1, 3))
        scores = [[sqrt(sum((a * w) ** 2 for a, w in zip(mask, weights))) for mask in masks]
                  for weights in directions]
        for activity in product((F(0), F(1, 4), F(1, 2), F(3, 4), F(1)), repeat=3):
            rhs = (F(1),) + activity
            best = [0.0] * len(directions)
            for basis, inverse in bases:
                masses = [sum(a * b for a, b in zip(row, rhs)) for row in inverse]
                if min(masses) >= 0:
                    for j, score in enumerate(scores):
                        best[j] = max(best[j], sum(mass * score[i] for mass, i in zip(masses, basis)))
            for weights, threshold in zip(directions, best):
                self.assertAlmostEqual(triple_support(activity, weights), threshold, places=12)


if __name__ == '__main__':
    main()
