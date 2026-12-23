# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent checks using literal label strings and rational probabilities."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
import unittest

from partitions import all_times, compatible, counts, frontier, radius


def tagged(q, k, t):
    """Enumerate all queries, then form the true tag string for each input."""
    labels = list(combinations(range(q), k))
    for path in product(labels, repeat=t):
        cells = {}
        for x in range(q):
            bits = tuple(int(x in label) for label in path)
            cells.setdefault(bits, []).append(x)
        for bits, cell in cells.items():
            yield path, bits, cell


def literal_costs(q, k, t, positive):
    """Construct simultaneous candidates at horizons 1 and t.

    From each first-tag pool take its highest multiplicities first, uniformly
    randomizing ties. Check the overlap separately on every genuine input.
    """
    atoms = list(tagged(q, k, t))
    cap = F(1, comb(q, k)**t)
    sizes = Counter((bits[0], len(cell)) for _, bits, cell in atoms)
    left = [1-positive, positive]
    law = {}
    for b, h in sorted(sizes, reverse=True):
        law[b,h] = min(cap, left[b]/sizes[b,h])
        left[b] -= law[b,h]*sizes[b,h]
    if any(left):
        raise ArithmeticError("unassigned probability")
    first = Counter()
    final_overlaps = [F(0)]*q
    for path, bits, cell in atoms:
        p = law[bits[0], len(cell)]
        first[path[0], bits[0]] += p
        for x in cell:
            final_overlaps[x] += min(cap, p)
    if sum(first.values()) != 1:
        raise ArithmeticError("missing probability")
    first_overlaps = [sum(min(F(1, comb(q, k)), p)
                          for (label, bit), p in first.items() if bit == (x in label))
                      for x in range(q)]
    if len(set(first_overlaps)) != 1 or len(set(final_overlaps)) != 1:
        raise ArithmeticError("symmetry")
    return 1-first_overlaps[0], 1-final_overlaps[0]


class PartitionTests(unittest.TestCase):
    def test_exhaustive_histograms(self):
        cases = [(q,k,t) for q in range(2,7) for k in range(1,q)
                 for t in range(1,4)] + [(7,3,2)]
        for q,k,t in cases:
            hist = Counter(len(cell) for _, _, cell in tagged(q,k,t))
            self.assertEqual(hist, counts(q,k,t))
            flat = sorted(hist.elements(), reverse=True)
            n = comb(q,k)**t
            self.assertEqual(radius(q,k,t), (1-F(sum(flat[:n]), n*q),flat[n-1]))

    def test_counterexamples_per_input(self):
        for q,k,t,limit,r1,rt in [(5,2,3,F(4,25),F(2,5),F(337,500)),
                                  (7,3,2,F(1,7),F(3,7),F(152,245))]:
            step = limit/q
            self.assertEqual(frontier(q,k,1,t), [(0,step), (step,0)])
            for a in (F(0),limit/2,limit):
                self.assertEqual(literal_costs(q,k,t,a), (r1+a/q,rt+(limit-a)/q))

    def test_three_times(self):
        self.assertTrue(compatible(5,2,[1,2]))
        self.assertTrue(compatible(5,2,[2,3]))
        self.assertFalse(compatible(5,2,[1,3]))
        self.assertFalse(compatible(5,2,[1,2,3]))
        self.assertEqual(frontier(7,3,1,3),
                         [(0,F(97,8575)),(F(1,343),F(47,8575)),(F(72,8575),0)])

    def test_classification(self):
        for q in range(2,17):
            for k in range(1,q):
                side = min(k,q-k)
                self.assertEqual(all_times(q,k),
                                 side == 1 or (q,k) in ((4,2),(6,3)))
                self.assertEqual(compatible(q,k,[1,2]),
                                 2*k == q or q >= 3*side-1)

    def test_interval_against_weighted_sorting(self):
        for q in range(2,11):
            for k in range(1,q):
                for s,t in combinations(range(1,6), 2):
                    vs = frontier(q,k,s,t)
                    self.assertEqual(compatible(q,k,[s,t]), vs == [(0,0)])
                    self.assertEqual(vs, frontier(q,q-k,s,t))


if __name__ == "__main__":
    unittest.main()
