# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from collections import defaultdict
import unittest

import narrow
from oracle import vectors


def all_positive_sequences(tables):
    # Enumerate paths of the support directly, without consulting the lane labels.
    sequences = {(x,) for x, y, count in tables[0] if x > 0}
    for table in tables:
        possible = defaultdict(set)
        for x, y, count in table:
            if y > 0:
                possible[x].add(y)
        sequences = {s + (y,) for s in sequences for y in possible[s[-1]]}
    return sequences


class Narrow(unittest.TestCase):
    def test_bounds_and_prices(self):
        for d in range(6):
            with self.subTest(depth=d):
                m = 1 << d
                r = narrow.check_depth(d)
                self.assertEqual((r["items"], r["layers"]), (2*m-1, 4*m))
                self.assertEqual(r["achieved"], r["price_bound"])
                self.assertEqual(r["price_bound"], m)
                self.assertEqual(r["sum_independent"], (d+2)*m//2)
                self.assertLessEqual(r["max_width"], 5)
                self.assertLessEqual(r["alphabet"], d+5)

    def test_no_bypass(self):
        for d in range(6):
            m = 1 << d
            c = narrow.certificate(d)
            paths = all_positive_sequences(c["tables"])
            toll = set()
            for j, (table, price) in enumerate(zip(c["tables"], c["prices"])):
                for (x, y, count), cost in zip(table, price):
                    if cost:
                        self.assertEqual((count, cost), (1, 1))
                        toll.add((j, x, y))
            self.assertEqual(len(toll), m)
            intervals = set()
            for path in paths:
                visited = [j//4 for j, (a, b) in enumerate(zip(path, path[1:]))
                           if (j, a, b) in toll]
                self.assertTrue(visited)
                self.assertEqual(visited, list(range(visited[0], visited[-1]+1)))
                self.assertEqual(len(visited) % min(path), 0)
                self.assertGreaterEqual(len(visited), min(path))
                intervals.add((visited[0], visited[-1]))
            self.assertEqual(intervals, {(i, j) for i in range(m) for j in range(i, m)})
            self.assertEqual(len(paths), m*(m+1)//2)

    def test_full_joint_enumeration(self):
        for d in range(3):
            m = 1 << d
            outcomes = vectors(narrow.roster(d), m)
            self.assertEqual(max(map(sum, outcomes)), m)
            self.assertEqual([max(x) for x in zip(*outcomes)],
                             [m // (1 << i.bit_length()) for i in range(m)])


if __name__ == "__main__":
    unittest.main()
