# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Check saved follow-up data and quantitative claims without timing assumptions."""
import json
from pathlib import Path
from statistics import median, quantiles
import unittest

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE/name).read_text(encoding="utf-8"))


class DeploymentChecks(unittest.TestCase):
    def test_coverage_and_cost(self):
        rows = read("quality/gates.json")["rows"]
        oracle = read("quality/oracle.json")
        self.assertEqual([r["seed"] for r in rows], list(range(31000, 31100)))
        self.assertEqual(sum(r["menu"]["center_tv"] > .01 for r in rows), 46)
        self.assertEqual(oracle["exact_agreements"], 100)
        for key, count, size in (("menu", 36, 176), ("guarded_menu", 100, 192),
                                 ("uniform", 90, 256), ("guarded_uniform", 100, 256)):
            results = [r[key] for r in rows]
            for value in results:
                self.assertEqual(value["passes"], 25*value["d_numerator"] <= 2**40)
                self.assertLessEqual(value["center_tv"], value["tv_bound"] + 1e-14)
                self.assertEqual(value["payload_bytes"], 4*sum(value["bits"]))
            self.assertEqual(sum(r["passes"] for r in results), count)
            self.assertEqual(median(r["payload_bytes"] for r in results), size)
        for r, s in zip(rows, oracle["rows"], strict=True):
            self.assertEqual(r["seed"], s["seed"])
            self.assertEqual(r["guarded_menu"]["payload_bytes"], s["payload_bytes"])

    def test_eligibility(self):
        enlarged = read("quality/large.json")
        original = read("deployment.json")
        self.assertEqual(len(enlarged), 8)
        self.assertEqual(sum(r["status"] == "loaded" for r in enlarged), 5)
        for r, s in zip(enlarged, original, strict=True):
            self.assertEqual(r["seed"], s["seed"])
            if s["reference_margin_numerator"] <= 0:
                self.assertEqual(r["status"], "reference fails")
                self.assertNotIn("record_bytes", r)
                continue
            self.assertGreater(r["initial"]["center_tv"], .01)
            self.assertLessEqual(25*r["guarded"]["d_numerator"], 2**40)
            self.assertEqual(r["record_bytes"], r["capacity"]+288+28+3373)
            self.assertEqual(r["record_bytes"]-s["record_bytes"], 320)
            self.assertLessEqual(r["guarded"]["payload_bytes"], r["capacity"])

    def test_signing_records(self):
        for filename in ("bundle/results.json", "bundle/repeat.json"):
            saved = read(filename)
            self.assertEqual(saved["controls"], "passed")
            self.assertEqual([r["components"] for r in saved["results"]], [1, 2, 4, 8, 16])
            for row in saved["results"]:
                n = row["components"]
                for role, k in (("full", n), ("one", 1)):
                    load = row["loads"][role]
                    self.assertEqual(load["wire_bytes"]["component"], k*29929)
                    self.assertEqual(load["wire_bytes"]["index"], k*26556+38+32*n+3373)
                    self.assertEqual(load["bytes_saved"], (k-1)*3373-38-32*n)
                    self.assertEqual(load["aes_gcm_opens_each_method"], k)
                    self.assertEqual(load["verification_calls_each_algorithm"],
                                     dict(index=1, component=k))
                    t = load["timing"]
                    pairs = t["paired_elapsed_ns"]
                    self.assertEqual(len(pairs), 17)
                    pct = [100*(1-p["index"]/p["component"]) for p in pairs]
                    self.assertEqual(t["index_faster"], sum(v>0 for v in pct))
                    self.assertEqual(t["index_pct_saved_q1_median_q3"],
                                     [round(x, 3) for x in quantiles(pct, n=4, method="inclusive")])


if __name__ == "__main__":
    unittest.main()
