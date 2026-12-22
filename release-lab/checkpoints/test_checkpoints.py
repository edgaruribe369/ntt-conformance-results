# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
import json
import unittest
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path
from checkpoints import Grid, report


class Checkpoints(unittest.TestCase):
    def test_exhaustive(self):
        grids = cases = orders = subsets = 0
        for n in range(1, 6):
            for m in range(1, 5):
                samples = list(combinations_with_replacement(range(1, m+1), n))
                diagonals = list(combinations_with_replacement(range(n+1), m-1))
                for x, y in product(samples, repeat=2):
                    if len(set(x+y)) != m:
                        continue
                    grids += 1
                    left = [x.count(i) for i in range(1, m+1)]
                    right = [y.count(i) for i in range(1, m+1)]
                    g = Grid(left, right)
                    observed = set()
                    for q in set(permutations(y)):
                        orders += 1
                        observed.add(tuple(sum(a <= j and b <= j for a, b in zip(x, q))
                                           for j in range(m+1)))
                    feasible = set()
                    for inner in diagonals:
                        candidate = (0, *inner, n)
                        try:
                            g.validate(candidate)
                        except ValueError:
                            continue
                        feasible.add(candidate)
                    self.assertEqual(feasible, observed)
                    for c in observed:
                        cases += 1
                        witness = list(g.construction(c))
                        for j in range(1, m+1):
                            self.assertEqual(sum(v for a, b, v in witness if a == j), left[j-1])
                            self.assertEqual(sum(v for a, b, v in witness if b == j), right[j-1])
                            self.assertEqual(sum(v for a, b, v in witness if max(a, b) <= j), c[j])
                        chosen = g.anchors(c)
                        self.assertEqual(g.shortest_path(c), chosen)
                        for mask in range(1 << (m-1)):
                            subsets += 1
                            keep = [j for j in range(1, m) if mask & (1 << (j-1))]
                            count = sum(all(row[j] == c[j] for j in keep) for row in observed)
                            self.assertEqual(count == 1, set(chosen) <= set(keep))
                            data = [(j, c[j]) for j in keep]
                            if count == 1:
                                self.assertEqual(g.reconstruct(data), list(c))
                            else:
                                with self.assertRaises(ValueError):
                                    g.reconstruct(data)
        print(f"{grids} marginal pairs, {orders} distinct right orders, "
              f"{cases} diagonals, {subsets} checkpoint subsets")

    def test_bad_input(self):
        for x, y in [([1], [2]), ([0, 1], [0, 1]), ([1.0], [1]), ([], [])]:
            with self.assertRaises(ValueError):
                Grid(x, y)
        g = Grid([3, 1, 3], [3, 1, 3])
        for points in [[(1, 0), (2, 4)], [(1, 2), (1, 2)], [(1, -1)], [(4, 7)], []]:
            with self.assertRaises(ValueError):
                g.reconstruct(points)

    def test_replay(self):
        root = Path(__file__).resolve().parent
        data = report(root.parent / "paired/profiles.json")
        self.assertEqual(data, json.loads((root / "results.json").read_text(encoding="utf-8")))
        self.assertEqual(data["totals"]["all"], dict(pairs=23, texts=1988, internal=135,
                                                     ambiguous=111, needed=101))


if __name__ == "__main__":
    unittest.main()
