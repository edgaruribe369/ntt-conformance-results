# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from collections import defaultdict
from itertools import product
import json
from pathlib import Path
import unittest

import joined as j


class Intersections(unittest.TestCase):
    def test_sharp_for_all_tables_up_to_five_rows(self):
        for n in range(1, 6):
            found = defaultdict(set)
            for rows in product(list(product((False, True), repeat=2)), repeat=n):
                a, b = map(sum, zip(*rows))
                both = rows.count((True, True))
                found[a, b].add(both)
                self.assertEqual(j.stats((None, x, y, 1) for x, y in rows)["both"], both)
            for (a, b), possible in found.items():
                lo, hi = j.bounds(n, a, b)
                self.assertEqual(possible, set(range(lo, hi+1)))

    def test_weighted_strata(self):
        m = j.stats([(1, True, False, 5), (2, False, True, 5)])
        self.assertEqual((m["low"], m["high"]), (0, 0))
        self.assertEqual(j.bounds(10, 5, 5), (0, 5))

    def test_target_equality_and_limits(self):
        self.assertEqual(j.at_least(8, 10, 8), "PASS")
        self.assertEqual(j.at_least(7, 8, 8), "UNRESOLVED")
        self.assertEqual(j.at_least(6, 7, 8), "BELOW")
        with self.assertRaises(ValueError):
            j.bounds(5, 6, 4)
        with self.assertRaises(ValueError):
            list(j.phase_ranges([(True, False)], 0))

    def test_bucket_implementation_against_explicit_groups(self):
        rows = [(i % 3 == 0, i % 5 == 2) for i in range(36)]
        for width in (1, 2, 7, 11, 36, 41):
            for phase, interval in enumerate(j.phase_ranges(rows, width)):
                m = j.stats(((i+phase)//width, a, b, 1) for i, (a, b) in enumerate(rows))
                self.assertEqual((m["low"], m["high"]), interval)


class PublicReplay(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.results = j.study()

    def test_snapshot(self):
        self.assertEqual(self.results, json.loads((j.HERE/"summary.json").read_bytes()))

    def test_pooled(self):
        for name, expect in {
                "aligned": (950, 900, 950, 0), "separated": (900, 900, 950, 0),
                "light": (999, 998, 999, 41), "split": (0, 0, 500, 41)}.items():
            s = self.results["pooled_tls"][name]
            self.assertEqual((s["both"], s["low"], s["high"],
                              s["stride_37_width_41_resolved_phases"]), expect)
            self.assertEqual(s["widths"]["41"]["resolved_phases"], 41)
        aligned = self.results["pooled_tls"]["aligned"]["widths"]
        self.assertEqual([aligned[str(w)]["min_low"] for w in (41, 42, 50, 100)],
                         [930, 929, 925, 900])
        self.assertEqual(aligned["42"]["resolved_phases"], 41)
        fresh = self.results["fresh_tls"]
        self.assertEqual((fresh["both"], fresh["low"], fresh["high"]), (8, 0, 16))

    def test_retry(self):
        r = self.results["retry"]
        self.assertEqual(sum(c["n"] for c in r["matrix"]), 24)
        self.assertEqual(r["min_errors_final_only"], 6)
        for view, expected in (("all", (6, 14)), ("final", (6, 11)), ("shard_outcomes", (7, 8))):
            s = r["allow_retries"][view]
            self.assertEqual((s["both"], s["low"], s["high"]), (8, *expected))
        self.assertEqual(r["clean_only"]["both"], 3)
        cases = json.loads((j.STUDIES/"retry-study/holdout/cases.json").read_bytes())
        for case in cases:
            case["events"].reverse()
        self.assertEqual(j.retry(cases), r)
        cases[0]["expected"] = "BLOCK"
        with self.assertRaises(ValueError):
            j.retry(cases)

    def test_models_against_paired_report(self):
        reference = json.loads((j.HERE.parent/"paired/summary.json").read_bytes())["cohorts"]
        for cohort, report in self.results["models"].items():
            c, s = reference[cohort], report["new_failures"]
            self.assertEqual((c["newly_failing"], c["recovered"], c["min_new"], c["max_new"]),
                             (s["both"], s["neither"], s["low"], s["high"]))
            self.assertEqual(sum(report["zero_new_per_pair"].values()), c["pairs"])

    def test_revision_mismatch(self):
        with self.assertRaises(ValueError):
            j.read(Path(__file__), "profiles.json")


if __name__ == "__main__":
    unittest.main()
