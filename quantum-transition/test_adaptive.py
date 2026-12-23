# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exhaustive and cross-solver tests of the bounded frontier."""
from itertools import product
from pathlib import Path
import os
import random
import unittest

from adaptive import _plan, choose_adaptive, WIDTH_LIMIT
from benchmark import workloads
from fast_cost import choose_fast
from reserve import choose, reserve


class AdaptiveChecks(unittest.TestCase):
    def check_plan(self, jobs, result, expected):
        parts, budget, prices = jobs
        if expected is None:
            self.assertIsNone(result)
            return
        cost, selected = result
        self.assertEqual(cost, expected)
        self.assertEqual(selected, sorted(set(selected)))
        self.assertTrue(all(0 < i <= len(parts) for i in selected))
        self.assertEqual(cost, len(selected) if prices is None
                         else sum(prices[i - 1] for i in selected))
        self.assertLessEqual(reserve(parts, selected), budget)

    def test_enumeration(self):
        for seq in product((-2, 0, 3), repeat=6):
            parts = [seq[i:i + 2] for i in (0, 2, 4)]
            choices = []
            for mask in product((False, True), repeat=3):
                indices = [i+1 for i, selected in enumerate(mask) if selected]
                choices.append((reserve(parts, indices), indices))
            for prices in ((3, 1, 2), (0, 2, 0), (1, 1, 1)):
                table = [(need, sum(prices[i-1] for i in indices)) for need, indices in choices]
                for budget in range(19):
                    minimum = min((cost for need, cost in table if need <= budget), default=None)
                    job = (parts, budget, prices)
                    self.check_plan(job, choose_adaptive(*job), minimum)

    def test_seeded(self):
        rng = random.Random(832)
        for _ in range(2000):
            parts = [[rng.randrange(-8, 9) for _ in range(rng.randrange(0, 14))]
                     for _ in range(rng.randrange(0, 61))]
            prices = [rng.randrange(0, 10) for _ in parts]
            lower = reserve(parts, range(1, len(parts) + 1))
            upper = reserve(parts)
            for budget in (lower - 1, lower, rng.randint(lower, upper), upper):
                job = (parts, budget, prices)
                reference = choose(*job)
                minimum = None if reference is None else reference[0]
                self.check_plan(job, choose_adaptive(*job), minimum)
                self.check_plan(job, _plan(*job, 1), minimum)
                self.check_plan(job, choose_fast(*job), minimum)

    def test_fallback(self):
        k = 4 * WIDTH_LIMIT
        # Every coarse choice feasible in isolation, no two active together.
        parts = [[1, -1] * i for i in range(k + 1, 2*k + 1)]
        job = (parts, 2*k, list(range(1, k+1)))
        trace = []
        result = _plan(*job, WIDTH_LIMIT, trace)
        self.assertGreater(trace[-1], WIDTH_LIMIT)
        self.check_plan(job, result, sum(range(1, k)))
        self.check_plan(job, choose_adaptive(*job), choose(*job)[0])

    def test_boundary(self):
        for job, expected in [
            (([], 0, None), 0), (([], -1, None), None),
            (([[]] * 200, 0, None), 0),
            (([[-2, 2]] * 300, 2, None), 299),
            (([[-1, 1, 1, -1]], 1, None), None),
            (([[2, -2], [2, -2]], 2, [10**40, 10**40 + 1]), 10**40),
            (([[1, -2, 1]] * 500, 2, [0] * 500), 0)]:
            self.check_plan(job, choose_adaptive(*job), expected)
        with self.assertRaises(ValueError):
            choose_adaptive([[]], 1, [-1])
        with self.assertRaises(ValueError):
            choose_adaptive([[]], 1, [])

    @unittest.skipUnless(os.getenv('QKD_BASELINE_CSV'), 'set QKD_BASELINE_CSV for replay')
    def test_baseline(self):
        raw = Path(os.environ['QKD_BASELINE_CSV']).read_bytes()
        _, jobs, _ = next(workloads(raw))
        self.assertEqual(len(jobs), 216)
        trace = []
        for job in jobs:
            minimum = choose(*job)[0]
            self.check_plan(job, _plan(*job, WIDTH_LIMIT, trace), minimum)
            self.check_plan(job, choose_fast(*job), minimum)
        self.assertEqual([trace.count(w) for w in range(1, 5)], [971, 794, 106, 1])
        self.assertEqual(len(trace), 1872)


if __name__ == '__main__':
    unittest.main()
