# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from collections import defaultdict
from fractions import Fraction
import unittest

from dyadic import roster, tables, verify_depth
from oracle import vectors


def positive_paths(pairs):
    """All distinct end-to-end positive score sequences in the layered support."""
    current = {(x,) for x, y, count in pairs[0] if x}
    for table in pairs:
        after = defaultdict(set)
        for x, y, n in table:
            if x and y:
                after[x].add(y)
        current = {path + (z,) for path in current for z in after[path[-1]]}
    return current


class Dyadic(unittest.TestCase):
    def test_every_positive_path(self):
        for d in range(6):
            m = 1 << d
            rows = roster(d)
            self.assertEqual(len(rows), 2*m-1)
            pairs = tables(rows)
            self.assertEqual(len(pairs), 2*m+1)
            for edge in pairs:
                self.assertEqual(sum(v for x, y, v in edge), len(rows))
            for i in range(1, m+1):
                self.assertEqual(sum(v for x, y, v in pairs[2*i-1] if x == y == m), 1)
            paths = positive_paths(pairs)
            self.assertEqual(len(paths), m*(m+1)//2)
            used = set()
            for path in paths:
                gates = [i for i in range(1, m+1) if path[2*i-1] == path[2*i] == m]
                self.assertTrue(gates)
                self.assertEqual(gates, list(range(gates[0], gates[-1]+1)))
                self.assertLessEqual(min(path), len(gates))
                self.assertEqual(len(gates) % min(path), 0)
                used.add((gates[0], gates[-1]))
            self.assertEqual(used, {(a, b) for a in range(1, m+1) for b in range(a, m+1)})

    def test_maxima_all_integer_cutoffs(self):
        for d in range(6):
            out = verify_depth(d)
            m = 1 << d
            self.assertEqual(out["sum_independent"], m*(2+d)//2)
            self.assertEqual(out["best_simultaneous_sum"], m)
            self.assertEqual(out["ratio"], str(Fraction(2, d+2)))
            self.assertEqual(out["dyadic_cutoffs_only_ratio"], str(Fraction(m, 2*m-1)))

    def test_all_linkages_tiny(self):
        for d in range(3):
            m = 1 << d
            outcomes = vectors(roster(d), m)
            self.assertEqual(max(map(sum, outcomes)), m)
            self.assertEqual([max(v) for v in zip(*outcomes)], verify_depth(d)["independent_maxima"])


if __name__ == "__main__":
    unittest.main()
