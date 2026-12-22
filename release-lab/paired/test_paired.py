# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Deterministic tests. Run from this directory with python3 -B -m unittest."""
from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import paired as p


def doc(*tables):
    return dict(schema=p.SCHEMA, pairs=[
        dict(cohort="g", base="base", adapter=str(i), cells=cells)
        for i, cells in enumerate(tables)])


class Math(unittest.TestCase):
    def test_endpoints_and_fraction(self):
        cells = [[3, 0, 1, 2], [3, 1, 3, 1]]
        self.assertEqual(p.pair_metrics(cells, 0)["newly_failing"], 0)
        self.assertEqual(p.pair_metrics(cells, 666666)["newly_failing"], 1)
        self.assertEqual(p.pair_metrics(cells, 666667)["newly_failing"], 2)
        self.assertEqual(p.pair_metrics(cells, p.PPM)["newly_failing"], 2)
        self.assertEqual(p.pair_metrics([[1, 1, 1, 1]], 0)["candidate_below"], 0)

    def test_balanced_swaps_and_per_pair_cap(self):
        swaps = [[1, 0, 1, 2], [1, 1, 0, 2]]
        d = doc(swaps, swaps)
        out = p.assess(d, cap=2)
        self.assertEqual(out["decision"], "WITHIN_CAP")
        self.assertEqual(out["cohorts"]["g"]["newly_failing"], 4)
        self.assertEqual(out["cohorts"]["g"]["recovered"], 4)
        self.assertEqual(p.assess(d, cap=1)["decision"], "HOLD")
        self.assertEqual(p.assess(d)["decision"], "REPORT")

    def test_stratified_bounds(self):
        # Pooling would give [0, 4]. Each length instead has a forced transition.
        r = p.pair_metrics([[1, 0, 1, 4], [2, 2, 0, 4]], p.PPM)
        self.assertEqual((r["min_new"], r["max_new"]), (4, 4))

    def test_all_binary_assignments_up_to_six(self):
        for n in range(1, 7):
            observed = defaultdict(set)
            predicted = {}
            for outcome in product(range(4), repeat=n):
                columns = [divmod(x, 2) for x in outcome]
                cells = [[1, a, b, f] for (a, b), f in Counter(columns).items()]
                a, b = map(sum, zip(*columns))
                lost = columns.count((0, 1))
                observed[a, b].add(lost)
                result = p.pair_metrics(cells, p.PPM)
                self.assertEqual(result["newly_failing"], lost)
                self.assertEqual(result["recovered"], columns.count((1, 0)))
                self.assertEqual(lost - result["recovered"], b - a)
                bounds = (result["min_new"], result["max_new"])
                self.assertEqual(predicted.setdefault((a, b), bounds), bounds)
            for key, (lo, hi) in predicted.items():
                self.assertEqual(observed[key], set(range(lo, hi + 1)))

    def test_areas_against_every_integer_cutoff(self):
        cells = [[3, 1, 2, 4], [7, 5, 1, 2], [1, 0, 0, 3], [1, 1, 0, 1]]
        lost = got = 0
        for n, b, c, f in cells:
            old, new = (n - b) * p.PPM, (n - c) * p.PPM
            for t in range(p.PPM + 1):
                if new < t * n <= old:
                    lost += f
                elif old < t * n <= new:
                    got += f
        for t in (0, 500000, p.PPM):
            r = p.pair_metrics(cells, t)
            self.assertEqual((r["new_area_ppm"], r["recovery_area_ppm"]), (lost, got))


class Inputs(unittest.TestCase):
    def test_invalid_cells(self):
        for bad in [[], [[0, 0, 0, 1]], [[2, -1, 0, 1]], [[2, 0, 3, 1]],
                    [[1, 0, 0, 0]], [[1, True, 0, 1]], [[1.0, 0, 0, 1]],
                    [[1, 0, 0, 1]] * 2, [[1, 0, 0, p.LIMIT], [1, 1, 1, 1]],
                    [[1, 2, 3]], [["1", 0, 1, 1]]]:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                p.assess(doc(bad))

    def test_invalid_metadata(self):
        valid = doc([[1, 0, 1, 1]])
        item = valid["pairs"][0]
        for bad in [doc(), dict(valid, schema="wrong"), dict(valid, other=0),
                    dict(valid, pairs=[item, item]), dict(valid, pairs=[dict(item, base=" ")]),
                    dict(valid, pairs=[dict(item, int_id=1)])]:
            with self.assertRaises(ValueError):
                p.assess(bad)
        for t in (-1, p.PPM + 1, False, 0.2):
            with self.assertRaises(ValueError):
                p.assess(valid, t)
        for cap in (-1, False, 0.2):
            with self.assertRaises(ValueError):
                p.assess(valid, cap=cap)

    def test_source_guards(self):
        a = [[0, 1.2, 0, 1.0], [0, 1.4, 0, 1]]
        b = [[0, 1.2, 0, 0], [0, 1.4, 0, 0]]
        self.assertEqual(p.paired_cells(a, a, b, 2, 2), [[2, 1, 0, 2]])
        for bad in [a[:1], b[::-1], [[0, 1.2, 0, 1.1], a[1]],
                    [[float("nan"), 1.2, 0, 0], b[1]]]:
            with self.assertRaises(ValueError):
                p.paired_cells(a, a, bad, 2, 2)
        dupe = [a[0], a[0]]
        with self.assertRaises(ValueError):
            p.paired_cells(dupe, dupe, dupe, 2, 2)

    def test_cli(self):
        cmd = [sys.executable, "-B", str(p.HERE / "paired.py"), "assess"]
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "profile.json"
            path.write_text(json.dumps(doc([[1, 0, 1, 1]])), encoding="utf-8")
            for args, code in [([], 0), (["--max-newly-failing", "1"], 0),
                               (["--max-newly-failing", "0"], 1), (["--minimum-ppm", "-1"], 2)]:
                run = subprocess.run([*cmd, str(path), *args], capture_output=True)
                self.assertEqual(run.returncode, code)
                if code != 2:
                    self.assertEqual(json.loads(run.stdout)["decision"] == "HOLD", code == 1)
            for data in [b'{"pairs":[],"pairs":[]}', b'\xff', b'{}', b'{']:
                path.write_bytes(data)
                run = subprocess.run([*cmd, str(path)], capture_output=True)
                self.assertEqual(run.returncode, 2)
                self.assertFalse(run.stdout)
                self.assertNotIn(b"Traceback", run.stderr)

    def test_published_snapshot(self):
        out = p.assess(p.read_profile(p.HERE / "profiles.json"))
        self.assertEqual(out, p.read_profile(p.HERE / "summary.json"))
        self.assertEqual(len(out["pairs"]), 23)
        keys = ("pairs", "texts", "baseline_below", "candidate_below", "newly_failing",
                "recovered", "min_new", "max_new", "new_area_ppm", "recovery_area_ppm",
                "pairs_with_new", "fewer_but_new")
        for cohort, expected in [
                ("small", (18, 1728, 231, 129, 41, 143, 3, 129, 781300, 2651165, 13, 8)),
                ("qwen4", (5, 260, 182, 176, 11, 17, 2, 26, 650000, 1254165, 3, 2))]:
            self.assertEqual(tuple(out["cohorts"][cohort][k] for k in keys), expected)


if __name__ == "__main__":
    unittest.main()
