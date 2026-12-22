# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent finite checks of the synthetic routing experiment."""
import itertools as it
from fractions import Fraction
import random
import unittest

import router as r


def greedy_case():
    """Two close alternatives sit at opposite ends of the greedy scan order."""
    nominal = (-1/32, 1/32, 1/32, 1/32, -1/4, -1/4, -1/4, -1/32)
    return dict(weights=[[v] + [0]*31 for v in nominal],
                box=[(3/4, 1)] + [(-1, 1)]*31, selected=[1, 2, 3])


class RouterTests(unittest.TestCase):
    def test_all_two_edge_monotone_tables(self):
        # Each failing set is a down-set in [3] x [3]. Each row is a prefix
        # of failures, with nonincreasing prefix lengths over increasing levels.
        choices = []
        for lengths in it.combinations_with_replacement(range(4), 3):
            choices.append({(b, c): -1 if j < lengths[2-i] else 1
                            for i, b in enumerate(r.BITS) for j, c in enumerate(r.BITS)})
        self.assertEqual(len(choices), 20)
        count = 0
        for selected, edges in [((0,), [(0, 1), (0, 2)]),
                                ((0, 1), [(0, 2), (1, 2)])]:
            for tables in it.product(choices, repeat=2):
                tests = dict(zip(edges, tables))
                exact = [sum(bits) for bits in it.product(r.BITS, repeat=3)
                         if all(tests[i, j][bits[i], bits[j]] > 0 for i, j in edges)]
                if not exact:
                    with self.assertRaises(ValueError):
                        r._cut(3, 2, selected, tests)
                else:
                    bits = r._cut(3, 2, selected, tests)
                    self.assertEqual(sum(bits), min(exact))
                    self.assertTrue(all(tests[i, j][bits[i], bits[j]] > 0 for i, j in edges))
                count += 1
        self.assertEqual(count, 800)

    def test_explicit_corners(self):
        rng = random.Random(43217)
        for _ in range(128):
            left, right, box = ([[*sorted([rng.randint(-8, 8), rng.randint(-8, 8)])]
                                 for _ in range(2)] for _ in range(3))
            exact = min(sum((u-v)*x for u, v, x in zip(a, b, h))
                        for a in it.product(*left)
                        for b in it.product(*right)
                        for h in it.product(*box))
            self.assertEqual(exact, r._margin(left, right, box))

    def test_ties_and_nested_hulls(self):
        for b in r.BITS:
            step = r.S >> (b-1)
            for code in range(-7, 7):
                midpoint = (2*code+1)*step//2
                self.assertEqual(r._code(midpoint, b), round(Fraction(midpoint, step)))
        for w in range(-r.S, 7*r.S//8, 1307):
            (l, u), (m, v), (n, z) = [r._hull(w, b) for b in r.BITS]
            self.assertTrue(l <= m <= n <= w <= z <= v <= u)

    def test_three_examples_and_packing(self):
        for idx, expected in enumerate(((256, 512, 256, 176),
                                       (192, 256, 192, 128),
                                       (320, 512, 320, 144))):
            case = r.example(idx)
            report = r.solve(case)
            self.assertTrue(report["optimality_checked"])
            self.assertEqual(tuple(report[name] for name in
                                   ("bytes", "uniform_bytes", "greedy_bytes",
                                    "fixed_only_bytes")), expected)
            bits = report["bits"]
            self.assertTrue(r.feasible(case, bits))
            self.assertGreater(report["minimum_margin"], 0.0)
            payload = r.pack(case, bits)
            self.assertEqual(len(payload), report["bytes"])
            # Rebuild the entire bit string using Fraction and Python's ties-even.
            stream = "".join(format(round(Fraction(x)*2**(b-1)) % 2**b, f"0{b}b")
                             for row, b in zip(case["weights"], bits) for x in row)
            self.assertEqual(stream, "".join(format(a, "08b") for a in payload))

    def test_common_schedule(self):
        cases = [r.example(i) for i in range(3)]
        best = min((sum(b)*4, b) for b in it.product(r.BITS, repeat=8)
                   if all(r.feasible(case, b) for case in cases))
        self.assertEqual(best, (352, (16, 16, 16, 16, 8, 4, 8, 4)))

    def test_greedy_gap(self):
        report = r.solve(greedy_case())
        self.assertEqual(report["bytes"], 160)
        self.assertEqual(report["greedy_bytes"], 176)

    def test_fail_closed(self):
        identical = dict(weights=[[0,0],[0,0]], box=[(1,1),(-1,1)], selected=[0])
        self.assertFalse(r.feasible(identical, [16,16]))
        with self.assertRaises(ValueError):
            r.solve(identical)
        for bad in ([4]*7, [4]*7+[12], [4.0]*8):
            with self.assertRaises(ValueError):
                r.pack(r.example(0), bad)
        for bad in (1, 17/16, float("nan"), float("inf"), 1/7):
            case = r.example(0)
            case["weights"][0][0] = bad
            with self.assertRaises(ValueError):
                r.solve(case)


if __name__ == "__main__":
    unittest.main()
