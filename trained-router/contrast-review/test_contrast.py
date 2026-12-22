# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact threshold candidates versus literal exhaustive code assignment search.

Run with Python 3.10+. All arithmetic in the search uses integer grid units.
"""
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import comb
import unittest


def threshold_optima(values, step, limit):
    """Return n times centered SSE and every canonical optimal code vector.

    Values and positive step are integers in the same arbitrary units. Rational
    inputs can be converted to integers by a common denominator. Canonical
    representatives have smallest code zero.
    """
    if (not values or any(type(v) is not int for v in values)
            or type(step) is not int or step <= 0
            or type(limit) is not int or limit < 0
            or max(values)-min(values) > step*limit):
        raise ValueError("empty input, invalid grid or range larger than Ls")
    low = min(values)
    parts = [divmod(x-low, step) for x in values]
    candidates = {}
    for cut in sorted({rem for _, rem in parts}):
        codes = tuple(q + (rem > cut) for q, rem in parts)
        if min(codes) != 0 or max(codes) > limit:
            raise ArithmeticError("threshold unexpectedly outside the grid")
        residuals = [x-step*c for x, c in zip(values, codes)]
        score = len(values)*sum(e**2 for e in residuals) - sum(residuals)**2
        candidates[codes] = score
    optimum = min(candidates.values())
    return optimum, {codes for codes, score in candidates.items() if score == optimum}


def brute(values, step, limit):
    """Independent oracle, explicitly summing every unordered pair for all codes."""
    best, optima = None, set()
    n = len(values)
    pairs = [(i, j, values[i]-values[j]) for i in range(n) for j in range(i)]
    for codes in product(range(limit+1), repeat=n):
        score = sum((target-step*(codes[i]-codes[j]))**2 for i, j, target in pairs)
        if best is None or score < best:
            best, optima = score, set()
        if score == best:
            shift = min(codes)
            optima.add(tuple(q-shift for q in codes))
    return best, optima


class ContrastTests(unittest.TestCase):
    def test_grids(self):
        total, assignments = 0, 0
        for n, limit, step in ((6, 1, 6), (4, 3, 6), (6, 3, 2), (3, 7, 4)):
            count = 0
            for rest in combinations_with_replacement(range(limit*step+1), n-1):
                values = (0,)+rest
                actual = threshold_optima(values, step, limit)
                expected = brute(values, step, limit)
                if actual != expected:
                    self.fail((n, limit, step, values, actual, expected))
                if 12*actual[0] > (n*n-1)*step*step:
                    self.fail(("bound exceeded", n, limit, step, values))
                count += 1
            self.assertEqual(count, comb(limit*step+n-1, n-1))
            total += count
            assignments += count * (limit+1)**n
        print(f"Columns {total}, literal assignments {assignments}")

    def test_equal_spacing_attains_fixed_step_bound(self):
        for n in range(1, 11):
            score, _ = brute(tuple(range(n)), n, 1)
            self.assertEqual(12*score, (n*n-1)*n*n)

    def test_repeated_fraction_ties_and_permutations(self):
        self.assertEqual(threshold_optima((0, 1), 2, 1), (1, {(0, 0), (0, 1)}))
        for values in ((9,), (2, 2, 2), (6, 1, 3, 1), (-1, -5, -3, 1), (9, 6, 3)):
            expected = brute(values, 2, 3)
            for shift in (-100, 0, 173):
                moved = tuple(x + shift for x in values)
                self.assertEqual(threshold_optima(moved, 2, 3), expected)

    def test_fixed_nearest_can_be_suboptimal(self):
        # Residuals for minimum-anchored nearest are (0,49,-49).
        score, codes = threshold_optima((0, 49, 51), 100, 1)
        self.assertLess(score, 3*(49**2+49**2))
        self.assertNotIn((0, 0, 1), codes)

    def test_step_selection_is_a_separate_problem(self):
        # W=(0,1,5), L=3. Multiply W and s by 21 to keep integer units.
        for step, expected in ((35, Fraction(8, 27)), (36, Fraction(2, 7))):
            score, choices = brute((0, 21, 105), step, 3)
            self.assertEqual(Fraction(score, 3*21**2), expected)
            self.assertIn((0, 1, 3), choices)

    def test_degenerate_or_out_of_range(self):
        for bad in (((), 1, 3), ((1, 1), 0, 3), ((0, 7), 2, 3)):
            with self.assertRaises(ValueError):
                threshold_optima(*bad)
        self.assertEqual(threshold_optima((7, 7, 7), 1, 0), (0, {(0, 0, 0)}))


if __name__ == "__main__":
    unittest.main()
