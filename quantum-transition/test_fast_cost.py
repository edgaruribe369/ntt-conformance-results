# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Set QKD_BASELINE_CSV to the pinned baseline path to include the data replay."""
from itertools import product
from pathlib import Path
from random import Random
import os
import unittest

from fast_cost import minimum_cost, choose_fast
from reserve import choose, read, reserve, summary


class FastCostChecks(unittest.TestCase):
    def check_plan(self, parts, limit, costs, expected):
        self.assertEqual(minimum_cost(parts, limit, costs), expected)
        result = choose_fast(parts, limit, costs)
        if expected is None:
            self.assertIsNone(result)
            return
        cost, selected = result
        prices = [1] * len(parts) if costs is None else costs
        self.assertEqual(cost, expected)
        self.assertEqual(selected, sorted(set(selected)))
        self.assertTrue(all(1 <= j <= len(parts) for j in selected))
        self.assertEqual(cost, sum(prices[j - 1] for j in selected))
        self.assertLessEqual(reserve(parts, selected), limit)

    def compare(self, parts, limit, costs):
        result = choose(parts, limit, costs)
        self.check_plan(parts, limit, costs, None if result is None else result[0])

    def test_all_small(self):
        # All 729 inputs, all rate limits, all eight subsets, nonuniform prices.
        costs = (3, 1, 2)
        for seq in product((-2, 0, 3), repeat=6):
            parts = [seq[i:i + 2] for i in (0, 2, 4)]
            options = []
            for mask in product((False, True), repeat=3):
                chosen = [i + 1 for i, bit in enumerate(mask) if bit]
                options.append((reserve(parts, chosen), sum(costs[i-1] for i in chosen)))
            for limit in range(19):
                expected = min((p for h, p in options if h <= limit), default=None)
                self.check_plan(parts, limit, costs, expected)

    def test_weighted(self):
        rng = Random(315)
        for _ in range(2000):
            parts = [[rng.randrange(-6, 7) for _ in range(rng.randrange(9))]
                     for _ in range(rng.randrange(1, 52))]
            prices = [rng.randrange(12) for _ in parts]
            lower = reserve(parts, range(1, len(parts)+1))
            upper = reserve(parts)
            for limit in (lower - 1, lower, rng.randint(lower, upper), upper):
                self.compare(parts, limit, prices)

    def test_edges(self):
        self.check_plan([], 0, None, 0)
        self.check_plan([], -1, None, None)
        self.check_plan([[1]], 0, None, None)
        self.check_plan([[4, -4]], 4, [1], 0)  # A rise can exceed its own cutoff.
        self.check_plan([[1, -1]] * 500, 2, [1] * 500, 0)
        self.check_plan([[1, -1]] * 500, 1, [1] * 500, 499)
        self.check_plan([[]] * 500, 0, [0] * 500, 0)
        with self.assertRaises(ValueError):
            minimum_cost([[]], 1, [])
        with self.assertRaises(ValueError):
            minimum_cost([[]], 1, [-1])
        parts = [[2, -2], [5], [-3, 3]]
        for price in ((0, 2, 7), (10**30, 1, 10**30 + 1), (9, 4, 1)):
            for limit in range(4, 12):
                self.compare(parts, limit, price)

    @unittest.skipUnless(os.getenv('QKD_BASELINE_CSV'), 'set QKD_BASELINE_CSV for data replay')
    def test_baseline(self):
        runs = read(Path(os.environ['QKD_BASELINE_CSV']).read_bytes())
        count = 0
        for rates in runs.values():
            supply = [r // 256 for r in rates]
            for load in (90, 95, 99):
                demand = load * sum(supply) // (100 * len(supply))
                seq = [demand - v for v in supply]
                lower = summary(seq)[3]
                for width in (5, 7, 15, 21, 35, 105):
                    parts = [seq[i:i + width] for i in range(0, len(seq), width)]
                    weights = [(3*i + 1) % 7 for i in range(len(parts))]
                    for limit in (lower, 11*lower//10):
                        for costs in (None, weights):
                            self.compare(parts, limit, costs)
                            count += 1
        self.assertEqual(count, 216)


if __name__ == '__main__':
    unittest.main()
