# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Check size identities on the saved table. Set FAIR_SOURCE for a full replay."""
from collections import Counter
import json
import os
from pathlib import Path
import unittest
import representation as study

DATA = json.loads(Path(__file__).with_name("representation.json").read_text())


class Sizes(unittest.TestCase):
    def test_accounting(self):
        self.assertEqual(DATA["signature_budget"], 64+3309)
        self.assertEqual(DATA["single_overhead"], study.overhead())
        self.assertEqual(DATA["paired_overhead"], study.overhead(True))
        for row in DATA["payload_rows"]:
            for method in ("ordinary", "column"):
                one = row[method]
                self.assertEqual(one["ordered_u8"], row["texts"])
                self.assertEqual(one["ordered_u32"], row["texts"]*4)
                self.assertLess(one["marginal"], one["pilot"])
            self.assertEqual(row["paired"]["ordered_u8"], row["texts"]*2)
            self.assertEqual(row["paired"]["joint_u8"] % 3, 0)
        self.assertEqual(study.summary(DATA["payload_rows"]), DATA["all"])

    def test_observed_crossovers(self):
        for length, down, up in ((192, 231, 129), (240, 182, 176)):
            rows = [r for r in DATA["payload_rows"] if r["positions_per_text"] == length]
            self.assertEqual(sum(r["fail_to_pass"]-r["pass_to_fail"] for r in rows), down-up)

    @unittest.skipUnless(os.environ.get("FAIR_SOURCE"), "set FAIR_SOURCE to the pinned source tree")
    def test_replay_and_every_cutoff(self):
        source = Path(os.environ["FAIR_SOURCE"])
        self.assertEqual(study.run(source), DATA)
        for _, n, count, a, b in study.subjects(source):
            x, y = ([int(r[3]) for r in rows] for rows in (a, b))
            table = study.sparse(x, y)
            self.assertEqual(sum(t for _, _, t in table), count)
            for allowed in range(n+1):
                observed = Counter((u > allowed, v > allowed) for u, v in zip(x, y))
                restored = Counter()
                for u, v, t in table:
                    restored[u > allowed, v > allowed] += t
                self.assertEqual(observed, restored)


if __name__ == "__main__":
    unittest.main()
