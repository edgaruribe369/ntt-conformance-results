# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
import unittest

import oracle
from flow import bounds, lower_witness


def tables(rows):
    cols = list(zip(*rows))
    return tuple(tuple(sorted((x, y, n) for (x, y), n in Counter(zip(a, b)).items()))
                 for a, b in zip(cols, cols[1:]))


class LinkageOracle(unittest.TestCase):
    def test_examples(self):
        self.assertEqual(oracle.vectors(oracle.TWO, 2), {(1, 0), (1, 1), (2, 0)})
        self.assertEqual(oracle.vectors(oracle.THREE, 3),
                         {(1, 0, 0), (2, 0, 0), (3, 0, 0), (1, 1, 1)})
        for rows, m in ((oracle.TWO, 2), (oracle.THREE, 3)):
            pairs = tables([tuple(map(int, row)) for row in rows])
            vs = oracle.vectors(rows, m)
            lower = lower_witness(pairs)
            decoded = [s for s, count in lower for _ in range(count)]
            self.assertEqual(tables(decoded), pairs)
            for t in range(1, m+1):
                attainable = {v[t-1] for v in vs}
                a, b = bounds(pairs, t)
                self.assertEqual(attainable, set(range(a, b+1)))
                self.assertEqual(sum(min(row) >= t for row in decoded), a)

    def test_state_compression(self):
        # All two-row four-layer rosters with three score levels.
        outcomes, sample = defaultdict(set), {}
        for rows in combinations_with_replacement(product(range(3), repeat=4), 2):
            key = tables(rows)
            sample[key] = rows
            outcomes[key].add(tuple(sum(min(row) >= t for row in rows) for t in (1, 2)))
        self.assertEqual(len(outcomes), 2754)
        for key, vs in outcomes.items():
            self.assertEqual(oracle.vectors(sample[key], 2), vs)

    def test_census(self):
        records = oracle.run()["census"]
        self.assertEqual([row["tables"] for row in records],
                         [18711, 37184, 2754, 54198, 27712, 21627])
        self.assertTrue(all(row["missing_low"] == 0 for row in records))
        self.assertEqual([row["missing_high"] for row in records], [0, 0, 0, 4, 0, 0])


if __name__ == "__main__":
    unittest.main()
