"""Independent tests of flag-mask support formulas for Clifford measurements."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from itertools import combinations, product
from math import log, sqrt
from unittest import TestCase


def solve_square(columns, values):
    """Return the exact solution for the selected mask masses, if unique."""
    n = len(values)
    rows = [[F(columns[j][i]) for j in range(n)] + [F(values[i])] for i in range(n)]
    for index in range(n):
        pivot = next((row for row in range(index, n) if rows[row][index]), None)
        if pivot is None:
            return None
        rows[index], rows[pivot] = rows[pivot], rows[index]
        rows[index] = [x / rows[index][index] for x in rows[index]]
        for row in range(n):
            if row == index:
                continue
            scale = rows[row][index]
            rows[row] = [a - scale * b for a, b in zip(rows[row], rows[index])]
    return tuple(row[-1] for row in rows)


def mask_vertices(rates):
    """Enumerate all basic feasible mask laws using exact rational arithmetic."""
    m = len(rates)
    masks = tuple(product((0, 1), repeat=m))
    result = set()
    for indices in combinations(range(len(masks)), m + 1):
        columns = [(1, *masks[i]) for i in indices]
        masses = solve_square(columns, (1, *rates))
        if masses is not None and min(masses) >= 0:
            result.add(tuple((masks[i], u) for i, u in zip(indices, masses) if u))
    return result


def weighted_support(law, weights):
    return sum(float(mass) * sqrt(sum(t * c * c for t, c in zip(mask, weights)))
               for mask, mass in law)


def support_three(rates, weights):
    b = tuple(abs(c) for c in weights)
    total = sum(rates)
    baseline = sum(float(r) * c for r, c in zip(rates, b))
    if total <= 1:
        return baseline
    pairs = [(i, j, 3 - i - j) for i, j in combinations(range(3), 2)]
    if total >= 2:
        return (float(total - 2) * sqrt(sum(c * c for c in b)) +
                sum(float(1 - rates[k]) * sqrt(b[i] * b[i] + b[j] * b[j])
                    for i, j, k in pairs))
    pair_budget = total - 1
    lower_masses = [max(F(0), pair_budget - rates[k]) for i, j, k in pairs]
    penalties = [b[i] + b[j] - sqrt(b[i] * b[i] + b[j] * b[j]) for i, j, k in pairs]
    return (baseline - sum(float(x) * cost for x, cost in zip(lower_masses, penalties)) -
            float(pair_budget - sum(lower_masses)) * min(penalties))


class CliffordSupports(TestCase):
    def test_asymmetric_three_support_against_all_mask_vertices(self):
        rates = (F(0), F(1, 4), F(1, 2), F(3, 4), F(1))
        directions = ((1, 1, 1), (0, 1, 2), (2, -1, 3), (4, 1, 2), (0, 0, 1), (3, 3, 1))
        for rate_tuple in product(rates, repeat=3):
            vertices = mask_vertices(rate_tuple)
            self.assertTrue(vertices)
            for direction in directions:
                best = max(weighted_support(law, direction) for law in vertices)
                self.assertAlmostEqual(best, support_three(rate_tuple, direction), places=12)

    def test_balanced_cardinality_is_not_optimal_for_unequal_weights(self):
        weights = (sqrt(3), 1, 1, 1)
        law = (((1, 0, 0, 0), F(1, 2)), ((0, 1, 1, 1), F(1, 2)))
        self.assertAlmostEqual(weighted_support(law, weights), sqrt(3))
        self.assertLess((2 + sqrt(2)) / 2, sqrt(3))

    def test_pairwise_compatibility_and_triple_sampling_gap(self):
        rates = (F(1, 2),) * 3
        contrast = F(9, 20)
        self.assertLess(contrast, F(1, 2))
        cap = support_three(rates, (1, 1, 1))
        self.assertAlmostEqual(cap, (1 + sqrt(2)) / 2)
        gap = 3 * contrast - cap
        self.assertGreater(gap, 2 * sqrt(6 * log(20) / 4000))


if __name__ == "__main__":
    import unittest
    unittest.main()
