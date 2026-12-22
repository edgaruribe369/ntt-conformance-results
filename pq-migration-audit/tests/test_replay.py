"""Replay the local pool study. Set PQAUDIT_POOL_CSV to use a different copy."""
import csv
import os
from pathlib import Path
import tempfile
import unittest

from pqaudit.core import audit


class PoolStudyReplay(unittest.TestCase):
    def test_schedules(self):
        default = (Path(__file__).resolve().parents[2] /
                   "studies/2026-12-22/pool-study/observed.csv")
        fixture = Path(os.environ.get("PQAUDIT_POOL_CSV", default))
        if not fixture.is_file() and "PQAUDIT_POOL_CSV" not in os.environ:
            self.skipTest("Pool study absent. Set PQAUDIT_POOL_CSV to observed.csv.")
        with fixture.open(encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream, strict=True))

        # Per-hop count, exact joint count, decision, first ambiguous budget.
        expected = {"light": (999, 999, "MEETS", None),
                    "aligned": (950, 950, "MEETS", 42),
                    "separated": (950, 900, "BELOW", 60),
                    "split": (500, 0, "BELOW", None)}
        self.assertEqual({r["schedule"] for r in rows}, set(expected))
        labels = {"H": "X25519MLKEM768", "X": "X25519"}
        for name, (single, joint, decision, budget) in expected.items():
            with self.subTest(schedule=name), tempfile.TemporaryDirectory() as temp:
                data = [r for r in rows if r["schedule"] == name]
                roster = Path(temp) / "roster.csv"
                observations = Path(temp) / "observations.csv"
                with roster.open("w", encoding="utf-8", newline="") as stream:
                    writer = csv.writer(stream)
                    writer.writerow(["request_id"])
                    writer.writerows([r["request"]] for r in data)
                with observations.open("w", encoding="utf-8", newline="") as stream:
                    writer = csv.writer(stream)
                    writer.writerow(["request_id", "hop", "group", "source"])
                    # Deliver origin observations in reverse order to require an ID join.
                    for hop, field, events in (("edge", "front_group", data),
                                               ("origin", "back_group", reversed(data))):
                        for row in events:
                            writer.writerow([row["request"], hop, labels[row[field]], "current"])
                args = (roster, observations, ["edge", "origin"], "93")
                result = audit(*args)
                self.assertEqual((result["requests"], result["required"]), (1000, 930))
                self.assertEqual((result["lower"], result["upper"]), (joint, joint))
                self.assertEqual(result["decision"], decision)
                self.assertEqual(result["first_ambiguous_budget"], budget)
                for hop in ("edge", "origin"):
                    self.assertEqual(result["hops"][hop], dict(
                        hybrid=single, other=1000-single, unknown=0, missing=0))
                if budget is not None:
                    before = audit(*args, max_moved=budget-1)
                    after = audit(*args, max_moved=budget)
                    self.assertEqual(before["decision"], decision)
                    self.assertEqual(after["decision"], "UNRESOLVED")


if __name__ == "__main__":
    unittest.main()
