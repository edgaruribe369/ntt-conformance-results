# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent corner enumeration, controls and cross-checks of public outputs."""
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
from random import Random
import unittest

import router as r
import study
from test_graph import edge_boxes
from test_router import greedy_case

HERE = Path(__file__).resolve().parent


class MenuTests(unittest.TestCase):
    def test_direct_corners(self):
        rng = Random(5015)
        for _ in range(40):
            w = [[rng.randint(-100, 100)/128 for _ in range(2)] for _ in range(2)]
            box = [sorted([rng.randint(-4, 4)/4 for _ in range(2)]) for _ in range(2)]
            table = study.menu(dict(weights=w, box=box, selected=[0]))[0, 1]
            def candidates(row, b):
                yield list(map(Fraction, row))
                for b1 in (4, 8, 16):
                    if b1 >= b:
                        scale = 2**(b1-1)
                        yield [Fraction(round(Fraction(v)*scale), scale) for v in row]
            for (b, c), val in table.items():
                exact = min(sum((a-d)*Fraction(x) for a, d, x in zip(u, v, h))
                            for u, v, h in product(candidates(w[0], b), candidates(w[1], c),
                                                  product(*box)))
                self.assertEqual(Fraction(val, r.S*r.S), exact)

    def test_non_nested_rounding(self):
        # At 4 bits the rounded winner is 1/8 and the runner-up zero.
        # At 8 bits these two distinct reference values tie.
        c = dict(weights=[[65/1024, 0], [63/1024, 0]],
                 box=[(1, 1), (0, 0)], selected=[0])
        self.assertTrue(r._passes(r._tables(c)[4], [4, 4]))
        self.assertFalse(r._passes(r._tables(c)[4], [8, 8]))
        self.assertFalse(r._passes(study.menu(c), [4, 4]))

    def test_hull_strict(self):
        c = dict(weights=[[5/16, 3/16]*3, [1/4]*5+[1/8]],
                 box=[(1, 1)]*6, selected=[0])
        self.assertFalse(r.feasible(c, [4, 4]))
        self.assertEqual(study.menu(c)[0, 1][4, 4], r.S*r.S//8)

    def test_greedy(self):
        c = greedy_case()
        a = study.analyze(c, study.menu(c))
        self.assertEqual((a["greedy"], a["payload"]), (176, 160))

    def test_membership_reduction(self):
        edges, cases = edge_boxes()
        tables = [study.menu(c) for c in cases]
        for mask in range(64):
            tests = [(e, t) for i, (e, t) in enumerate(zip(edges, tables)) if mask & (1 << i)]
            for bits in product(r.BITS, repeat=4):
                ok = all(r._passes(t, bits) for e, t in tests)
                self.assertEqual(ok, all(max(bits[u], bits[v]) >= 8 for (u, v), t in tests))

    def test_saved_fixtures(self):
        expected = json.loads((HERE/"study.json").read_text())["fixtures"]
        self.assertEqual(expected, json.loads(json.dumps(study.fixture_study())))

    def test_signed_demo(self):
        from package_demo import demo
        self.assertEqual(json.loads((HERE/"package-results.json").read_text()), demo())


if __name__ == "__main__":
    unittest.main()
