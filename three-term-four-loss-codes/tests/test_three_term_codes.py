# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact tests for three-term fixed-number four-loss codes."""

from fractions import Fraction as F
from itertools import combinations
from math import comb, gcd, prod, sqrt
import unittest


def orbit(x):
    """Ordered nodes of the real order-three fractional-linear orbit."""
    return (-(x + 1) / x, -1 / (x + 1), x)


def orbit_weights(nodes):
    """Use the two signed orthogonality equations for X(X+1)."""
    a, b, c = nodes
    raw = ((c - b) / (a * (a + 1)),
           -(c - a) / (b * (b + 1)),
           (b - a) / (c * (c + 1)))
    return tuple(weight / sum(raw) for weight in raw)


def moments(nodes, weights, order):
    return tuple(sum(w * x**degree for x, w in zip(nodes, weights))
                 for degree in range(order + 1))


def quad_weights(nodes, shared_moments):
    """Integrate the quadratic cardinal polynomials on three nodes."""
    weights = []
    for index, x in enumerate(nodes):
        y, z = [n for i, n in enumerate(nodes) if i != index]
        _, first, second = shared_moments[:3]
        weights.append((second - (y + z) * first + y * z) / ((x - y) * (x - z)))
    return tuple(weights)


def check_loss_images(test, words, total):
    """Verify all raw Gram compressions up through total loss four.

    The literal sparse Kraus images store squared amplitudes. Their supports
    are distinct, so no assumption on phases is needed for any cross term.
    """
    occupied_outputs = set()
    for lost in range(5):
        probabilities = [F(0) for _ in words]
        for first in range(lost + 1):
            second = lost - first
            norms = []
            for index, (nodes, weights) in enumerate(words):
                out = {(n - first, total - n - second)
                       for n in nodes if n >= first and total - n >= second}
                test.assertFalse(out & occupied_outputs)
                occupied_outputs.update(out)
                norm = sum(weight * comb(n, first) * comb(total - n, second)
                           for n, weight in zip(nodes, weights)
                           if n >= first and total - n >= second)
                norms.append(norm)
                probabilities[index] += norm
            test.assertEqual(norms, [norms[0]] * len(words))
        test.assertEqual(probabilities, [comb(total, lost)] * len(words))


def grid_triples(span):
    """Exhaust normalized three-word supports at span at most the bound."""
    answers = set()
    for tail in combinations(range(1, span + 1), 5):
        # The null vector of the degree-four moment rows on six ordered
        # distinct sites alternates in sign, so the first two rules interlace.
        used = (0,) + tail
        left, right = used[::2], used[1::2]
        fibers = {}
        for node in range(1, span + 1):
            if node in used:
                continue
            p = prod(node - root for root in left)
            q = prod(node - root for root in right)
            if p != q:
                fibers.setdefault(F(p, p - q), []).append(node)
        for nodes in fibers.values():
            if len(nodes) != 3:
                continue
            signed = [abs(F(1, prod(x - y for y in used if y != x)))
                      for x in left]
            lab_moments = moments(left, tuple(w / sum(signed) for w in signed), 4)
            weights = quad_weights(nodes, lab_moments)
            if all(w > 0 for w in weights) and moments(nodes, weights, 4) == lab_moments:
                answers.add(tuple(sorted((left, right, tuple(nodes)))))
    return answers


class ThreeTermLossTests(unittest.TestCase):
    def test_fractional_linear_orbits(self):
        expected = (F(1), F(-1, 2), F(1, 2), F(-1, 2), F(1))
        positive = [F(a, b) for a in range(1, 9) for b in range(1, 9)
                    if gcd(a, b) == 1]
        used = set()
        for x in positive:
            nodes = orbit(x)
            weights = orbit_weights(nodes)
            self.assertTrue(all(w > 0 for w in weights))
            self.assertFalse(set(nodes) & used)
            used.update(nodes)
            self.assertEqual(moments(nodes, weights, 4), expected)
            s = sum(nodes)
            self.assertTrue(all(n**3 - s*n**2 - (s + 3)*n - 1 == 0 for n in nodes))

    def test_order_three_family_raw_fock_operators(self):
        words = []
        for x in (F(1, 2), F(1), F(2)):
            nodes = orbit(x)
            scaled = tuple(30 * (n + 3) for n in nodes)
            self.assertTrue(all(value.denominator == 1 for value in scaled))
            words.append((tuple(int(n) for n in scaled), orbit_weights(nodes)))
        self.assertEqual([entry[0] for entry in words],
                         [(0, 70, 105), (30, 75, 120), (45, 80, 150)])
        check_loss_images(self, words, 150)

    def test_compact_qutrit_and_grid_minimum(self):
        small = ((0, 6, 9), (4, 7, 10), (5, 8, 14))
        self.assertFalse(grid_triples(13))
        self.assertEqual(grid_triples(14),
                         {small, ((0, 6, 11), (2, 7, 12), (3, 8, 14))})
        shared = tuple(map(F, (1, 7, F(154, 3), 392, 3108)))
        words = [(tuple(5*n for n in nodes), quad_weights(nodes, shared))
                 for nodes in small]
        self.assertEqual([entry[1] for entry in words],
                         [(F(1, 162), F(35, 54), F(28, 81)),
                          (F(7, 54), F(20, 27), F(7, 54)),
                          (F(28, 81), F(35, 54), F(1, 162))])
        self.assertTrue(all(moments(nodes, w, 4) == shared
                            for nodes, (_, w) in zip(small, words)))
        check_loss_images(self, words, 70)

    def test_separated_minimum_candidate(self):
        supports = ((0, 29, 46), (16, 35, 51), (21, 40, 68))
        shared = (F(1), F(952, 27), F(107576, 81), F(473144, 9), F(175865816, 81))
        words = [(nodes, quad_weights(nodes, shared)) for nodes in supports]
        for nodes, weights in words:
            self.assertTrue(all(weight > 0 for weight in weights))
            self.assertEqual(moments(nodes, weights, 4), shared)
        check_loss_images(self, words, 68)

    def test_fifth_loss_of_pitch_six_qutrit(self):
        supports = ((0, 6, 9), (4, 7, 10), (5, 8, 14))
        shared = tuple(map(F, (1, 7, F(154, 3), 392, 3108)))
        words = [(tuple(6*n for n in nodes), quad_weights(nodes, shared))
                 for nodes in supports]
        rows = []
        for first in range(6):
            rows.append(tuple(sum(w * comb(n, first) * comb(84-n, 5-first)
                                  for n, w in zip(nodes, weights))
                              for nodes, weights in words))
        first_rows = [(1349656, 1343608, 1337560), (5051760, 5082000, 5112240),
                      (9070880, 9010400, 8949920)]
        self.assertEqual(rows, first_rows + [r[::-1] for r in first_rows[::-1]])
        self.assertEqual([sum(col) for col in zip(*rows)], [comb(84, 5)] * 3)
        coefficient = sum((sqrt(a) - sqrt(b))**2 for row in rows
                          for a, b in combinations(row, 2)) / 9
        self.assertAlmostEqual(coefficient, 204.375919845748, places=8)
        self.assertAlmostEqual(coefficient / comb(84, 5), 6.62010280915e-6, places=13)


if __name__ == "__main__":
    unittest.main()
