# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from collections import Counter
from fractions import Fraction
import unittest

import harmonic
from oracle import vectors


class Harmonic(unittest.TestCase):
    def test_flow_and_price(self):
        for m in range(1, 6):
            with self.subTest(m=m):
                result = harmonic.check_m(m)
                factor = sum(Fraction(1, i) for i in range(1, m+1))
                self.assertEqual(result["ratio"], str(1/factor))
                self.assertEqual(result["achieved"], result["price_bound"])
                self.assertEqual(result["price_bound"], result["gates"])
                self.assertEqual(result["sum_independent"], result["gates"]*factor)

    def test_small_all_linkages(self):
        for m in range(1, 4):
            outcomes = vectors(harmonic.roster(m), m)
            total = harmonic.dimensions(m)["gates"]
            self.assertEqual(max(map(sum, outcomes)), total)
            self.assertEqual([max(x) for x in zip(*outcomes)], [total//t for t in range(1, m+1)])
            if m == 3:
                self.assertEqual(len(outcomes), 23)
                self.assertNotIn((6, 3, 2), outcomes)
                self.assertTrue({(6, 0, 0), (3, 3, 0), (2, 2, 2)} <= outcomes)

    def test_explicit_residue_class_paths(self):
        # Directly splice one passing path per residue, independently of max flow.
        for m in range(1, 6):
            c = harmonic.certificate(m)
            total = harmonic.dimensions(m)["gates"]
            rows = c["paths"]
            gate = m+3
            links = {}
            for row in rows[total:]:
                left = row.index(gate)
                right = len(row)-1-row[::-1].index(gate)
                self.assertEqual((left % 4, right % 4), (2, 1))
                i, j = 1+left//4, 1+right//4
                self.assertGreater(row[left+1], rows[i-1][left+1])
                links[i, j] = row
            self.assertEqual(len(links), len(rows)-total)
            for t in range(1, m+1):
                step = total//t
                used = [Counter() for _ in c["tables"]]
                for start in range(1, step+1):
                    path = list(rows[start-1])
                    for i in range(start, total-step+1, step):
                        j = i+step
                        left, right = 4*i-2, 4*j-3
                        path[left:right] = links[i, j][left:right]
                        path[right:] = rows[j-1][right:]
                    self.assertEqual(min(path), t)
                    for k, edge in enumerate(zip(path, path[1:])):
                        used[k][edge] += 1
                for table, taken in zip(c["tables"], used, strict=True):
                    allowed = Counter({(x, y): n for x, y, n in table})
                    self.assertFalse(taken - allowed)

    def test_dimensions(self):
        for m in (0, -1, False, 2.5):
            with self.assertRaises(ValueError):
                harmonic.dimensions(m)
        self.assertEqual(harmonic.dimensions(5),
                         dict(m=5, gates=60, items=223, layers=240,
                              sum_independent=137, ratio="60/137"))


if __name__ == "__main__":
    unittest.main()
