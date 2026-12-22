# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Check common cutoffs using independently counted integer comparisons."""
from collections import Counter
from itertools import product
import json
from pathlib import Path
import unittest

import intersection as a


def direct(cells, t, u):
    counts = Counter()
    for n, x, y, f in cells:
        success = (n-x)*a.M >= t*n, (n-y)*a.M >= u*n
        counts[success] += f
    return dict(both_pass=counts[True, True], newly_failing=counts[True, False],
                recovered=counts[False, True], both_fail=counts[False, False])


class IntersectionTests(unittest.TestCase):
    def test_published_profiles(self):
        observed = a.run()
        self.assertEqual(observed, json.loads(Path(__file__).with_name("sizes.json").read_text()))
        self.assertEqual(observed["integer_cutoffs_covered"], 23_000_023)
        self.assertEqual(sum(row["at_99"]["newly_failing"] for row in observed["rows"]), 52)
        self.assertEqual(sum(row["at_99"]["recovered"] for row in observed["rows"]), 160)

    def test_mixed_lengths_and_rounding(self):
        cells = [[1, 1, 0, 3], [7, 1, 2, 4], [3, 2, 0, 7], [100, 1, 1, 6],
                 [2000001, 1, 2, 8], [240, 0, 240, 9]]
        dist = a.three(cells)
        self.assertGreater(a.verify_thresholds(cells, dist), 1)
        for t in {0, 1, 333333, 333334, 990000, 990001, 999999, a.M}:
            self.assertEqual(a.transitions(dist, t), direct(cells, t, t))
        with self.assertRaises(ValueError):
            a.tables(cells)

    def test_mixed_length_pooled_counts_lost(self):
        left = [[1, 0, 0, 1], [2, 2, 2, 1]]
        right = [[1, 1, 1, 1], [2, 0, 0, 1]]
        self.assertEqual(a.three(left), a.three(right))
        self.assertEqual([sum(n-u for n, u, _, _ in cells) for cells in (left, right)], [1, 2])

    def test_different_thresholds_need_more(self):
        left = [[2, 2, 1, 1], [2, 1, 0, 1]]
        right = [[2, 2, 0, 1], [2, 1, 1, 1]]
        self.assertEqual(a.three(left), a.three(right))
        self.assertEqual(direct(left, 500000, a.M)["both_pass"], 1)
        self.assertEqual(direct(right, 500000, a.M)["both_pass"], 0)

    def test_binary_margins_and_overlap(self):
        # All ordered lists of four binary paired outcomes.
        for sequence in product(tuple(product((0, 1), repeat=2)), repeat=4):
            cells = [[1, x, y, f] for (x, y), f in Counter(sequence).items()]
            dist = a.three(cells)
            for t in (0, 1, a.M):
                self.assertEqual(a.transitions(dist, t), direct(cells, t, t))

    def test_repeated_histogram_and_roundtrip(self):
        cells = [[192, 0, 0, 25], [192, 1, 0, 12], [192, 0, 4, 16], [192, 3, 4, 43]]
        for k in (1, 2, 3, 16, 256, 65536):
            original = a.sizes(cells, k)
            scaled = [[n, x, y, f*k] for n, x, y, f in cells]
            self.assertEqual(original, a.sizes(scaled, 1))
            for joint, rows in zip((True, False), a.tables(cells, k)):
                for packed in (False, True):
                    body = a.encode(rows, joint, packed)
                    self.assertEqual(a.decode(body, 96*k, joint, packed), rows)
                    with self.assertRaises(ValueError):
                        a.decode(body[:-1], 96*k, joint, packed)

    def test_bad_input(self):
        for bad in ([], [[0, 0, 0, 1]], [[1, 1, 1, 0]], [[1, 0, 0, 1]]*2):
            with self.assertRaises(ValueError):
                a.three(bad)
        for t in (-1, True, 1.5, a.M+1):
            with self.assertRaises(ValueError):
                a.transitions(a.three([[1, 0, 1, 1]]), t)


if __name__ == "__main__":
    unittest.main()
