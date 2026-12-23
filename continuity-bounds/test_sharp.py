# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent finite checks of the balanced scalar construction."""
from collections import Counter
from fractions import Fraction as F
import unittest

from energy import transitions
from oracle import vectors
from sharp import measure, roster


class Sharp(unittest.TestCase):
    def test_tables_directly(self):
        self.assertEqual(roster([1]), [[1,1],[0,0]])
        for n in range(2, 11):
            values = list(range(n, 0, -1))
            for parallel in (False, True):
                rows = roster(values, parallel=parallel)
                self.assertEqual(len(rows), n+(n//2 if parallel else 1))
                pairs = [(i, j) for j in range(2, n+1) for i in range(1, j)]
                schedule = ([[pair for pair in pairs if sum(pair) == s]
                             for s in range(3, 2*n)] if parallel else [[pair] for pair in pairs])
                self.assertEqual(len(rows[0]), 1+3*len(schedule))
                tables = transitions(rows)
                for h, stage in enumerate(schedule):
                    idle = Counter((x, x) for x in values)
                    idle[0, 0] = len(rows)-n-len(stage)
                    for i, j in stage:
                        for x in (values[i-1], values[j-1]):
                            idle[x, x] -= 1
                    first, middle, last = (idle.copy() for _ in range(3))
                    for i, j in stage:
                        a, b = values[i-1], values[j-1]
                        first.update([(a,a), (b,b), (0,a)])
                        middle.update([(a,a), (a,b), (b,a)])
                        last.update([(a,a), (b,b), (a,0)])
                    for p, expected in enumerate((first, middle, last)):
                        actual = Counter({(x,y):f for x,y,f in tables[3*h+p]})
                        self.assertEqual(actual, +expected)

    def test_all_linkages(self):
        # Relabel by rank before enumeration, so no large denominator is expanded.
        for n in range(1, 8):
            ranks = list(range(n, 0, -1))
            for parallel in (False, True):
                outcomes = vectors(roster(ranks, parallel=parallel), n)
                self.assertEqual(tuple(map(max, zip(*outcomes))), tuple(ranks))
                for k in range(1, n+1):
                    self.assertIn((k,)*(n-k+1) + (0,)*(k-1), outcomes)
                for outcome in outcomes:
                    count = outcome[0]
                    if count:
                        self.assertTrue(all(k <= n-count+1 or not x
                                            for k, x in enumerate(outcome, 1)))
                for prices in (ranks, [F(1,i) for i in range(1,n+1)]):
                    gaps = [x-y for x,y in zip(prices, prices[1:]+[0])]
                    totals = [sum(x*g for x,g in zip(reversed(o), gaps)) for o in outcomes]
                    self.assertEqual(max(totals), max(k*v for k,v in enumerate(prices,1)))

    def test_witnesses_and_max_flow(self):
        for parallel in (False, True):
            for n in (1, 2, 4, 8, 12):
                v = [F(1,i) for i in range(1,n+1)]
                result = measure(v, parallel=parallel)
                self.assertEqual(result["inflation"], str(sum(v)))
                self.assertEqual(result["common"], "1")
            result = measure([13, F(21,2), 5, 4], parallel=parallel, floor=3)
            self.assertEqual(F(result["pointwise"]), 3*result["items"]+F(41,2))
            self.assertEqual(F(result["common"]), 3*result["items"]+15)

    def test_input_domain(self):
        for v in ([], [1,1], [1,2], [2,0], [True], [0.5]):
            with self.assertRaises(ValueError):
                roster(v)
        for kw in (dict(k=0), dict(k=3), dict(floor=-1), dict(floor=1), dict(parallel=1)):
            with self.assertRaises(ValueError):
                roster([2,1], **kw)


if __name__ == "__main__":
    unittest.main()
