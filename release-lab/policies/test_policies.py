# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independently enumerate matched records, every anchor subset and every informative policy list."""
from itertools import combinations_with_replacement, permutations, product
import json
from pathlib import Path
import unittest

from policies import Grid, answers, interval, minimum, report


class PolicySelection(unittest.TestCase):
    def test_permutation_oracle(self):
        grids = orders = cases = masks = lists = 0
        for n in range(1, 6):
            for m in range(1, 5):
                marginals = list(combinations_with_replacement(range(1, m+1), n))
                for x, y in product(marginals, repeat=2):
                    if len(set(x+y)) != m:
                        continue
                    grids += 1
                    g = Grid([x.count(i) for i in range(1, m+1)],
                             [y.count(i) for i in range(1, m+1)])
                    all_rows = set()
                    for p in set(permutations(y)):
                        orders += 1
                        all_rows.add(tuple(sum(a <= j and b <= j for a, b in zip(x, p))
                                           for j in range(m+1)))
                    questions = [(j, b) for j in range(m+1) for b in range(n+1)
                                 if len({r[j] >= b for r in all_rows}) == 2]
                    for c in all_rows:
                        cases += 1
                        e = [d-v for d, v in zip(g.d, c)]
                        spans = [interval(g, c, e, j, b) for j, b in questions]
                        options = []
                        for mask in range(1 << (m-1)):
                            masks += 1
                            inds = [j for j in range(1, m) if mask & (1 << (j-1))]
                            same = [r for r in all_rows if all(c[j] == r[j] for j in inds)]
                            forced = []
                            for j, b in questions:
                                outcomes = {r[j] >= b for r in same}
                                forced.append(outcomes.pop() if len(outcomes) == 1 else None)
                            self.assertEqual(answers(g, [(j, c[j]) for j in inds], questions), forced)
                            self.assertEqual([any(l <= j <= h for j in inds) for l, h in spans],
                                             [v is not None for v in forced])
                            determined = sum((v is not None) << i for i, v in enumerate(forced))
                            options.append((determined, len(inds)))
                        for subset in range(1 << len(questions)):
                            lists += 1
                            qs = [q for i, q in enumerate(questions) if subset & (1 << i)]
                            optimum = min(size for fixed, size in options if fixed & subset == subset)
                            chosen = minimum(g, c, qs)
                            self.assertEqual(len(chosen), optimum)
                            self.assertEqual(answers(g, chosen, qs), [c[j] >= b for j, b in qs])
        print(f"{grids} marginal pairs, {orders} arrangements, {cases} diagonals, "
              f"{masks} anchor subsets, {lists} informative policy lists")

    def test_fixed_and_duplicate_queries(self):
        g, c = Grid([1, 1, 2], [1, 1, 2]), [0, 0, 0, 4]
        fixed = [(0, 0), (0, 1), (1, -100), (2, 3), (3, 4), (3, 5)]
        self.assertEqual(minimum(g, c, fixed), [])
        self.assertEqual(answers(g, [], fixed), [True, False, True, False, True, False])
        qs = [(1, 1), (2, 1), (2, 1)]
        self.assertEqual(minimum(g, c, qs), [(2, 0)])
        self.assertEqual(answers(g, [(2, 0)], qs), [False]*3)
        self.assertEqual(answers(g, [], qs), [None]*3)

    def test_invalid(self):
        g, c = Grid([3, 1, 3], [3, 1, 3]), [0, 1, 2, 7]
        for invalid in [[(-1, 1)], [(1, 1.0)], [(4, 2)], [(True, 2)]]:
            with self.assertRaises(ValueError):
                minimum(g, c, invalid)
        for invalid in [[(1, 0), (2, 3)], [(1, 1), (1, 1)], [(0, 0)], [(2, -1)]]:
            with self.assertRaises(ValueError):
                answers(g, invalid, [(1, 1)])

    def test_archive(self):
        root = Path(__file__).resolve().parent
        data = report(root.parent / "paired/profiles.json")
        self.assertEqual(data, json.loads((root / "results.json").read_text(encoding="utf-8")))
        totals = data["totals"]["all"]
        self.assertEqual((totals["pairs"], totals["texts"], totals["full_anchors"]), (23, 1988, 101))
        self.assertEqual({name: row["anchors"] for name, row in totals["suites"].items()},
                         dict(occupied_cap0=78, grid_cap0=73, grid_cap1=69,
                              grid_cap2=68, grid_caps012=88, **{"99_cap0": 16}))


if __name__ == "__main__":
    unittest.main()
