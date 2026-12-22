"""Independent checks of the dashboard summaries and missing-data bounds."""
import itertools
import unittest
from pathlib import Path

from rollup import Session, load, pairs, scenarios, summary, value

H, C = "hybrid", "classical"


class RollupTests(unittest.TestCase):
    def test_cancellation(self):
        rows = load(Path(__file__).with_name("demo.jsonl"))
        r = summary(rows)
        self.assertEqual((r["dashboard_h"], r["current_h"]), (2, 2))
        self.assertEqual((r["known_over"], r["known_under"]), (1, 1))
        self.assertEqual((r["net_pp"], r["mismatch_pct"]), ("0.000000", "50.000000"))
        self.assertEqual(list(scenarios(rows)), list(scenarios(rows[::-1])))

    def test_direction(self):
        for claim, actual, net in ((H, C, 100), (C, H, -100)):
            r = summary([Session("a", claim, actual)])
            self.assertEqual(float(r["net_pp"]), net)
            self.assertEqual(float(r["mismatch_pct"]), 100)

    def test_missing_not_imputed(self):
        for missing in ({}, {"current_share": None}, {"current_share": 760}):
            row = dict(missing, first=H, second=H, server_group=H, client_group=H)
            self.assertIsNone(value(row))
        r = summary([Session("a", H, None), Session("b", C, C)])
        self.assertEqual(r["unknown"], 1)
        self.assertEqual(r["net_pp"], "")
        self.assertEqual(r["mismatch_pct"], "")
        with self.assertRaises(ValueError):
            list(scenarios([Session("a", H, None)]))

    def test_all_three_session_completions(self):
        for dashboard in itertools.product((H, C), repeat=3):
            for observed in itertools.product((H, C, None), repeat=3):
                cells = [Session(str(i), d, a) for i, (d, a) in enumerate(zip(dashboard, observed))]
                r = summary(cells)
                scores = []
                for actual in itertools.product(*[(x,) if x else (H, C) for x in observed]):
                    scores.append((actual.count(H), dashboard.count(H) - actual.count(H),
                                   sum(d != a for d, a in zip(dashboard, actual))))
                for metric, units, column in (("hybrid", "pct", 0), ("net", "pp", 1),
                                              ("mismatch", "pct", 2)):
                    outcomes = [row[column] * 100 / 3 for row in scores]
                    for extreme, fn in (("min", min), ("max", max)):
                        self.assertAlmostEqual(float(r[f"{metric}_{extreme}_{units}"]),
                                               fn(outcomes), places=6)

    def test_bad_cohorts(self):
        row = Session("a", H, H)
        for rows in ([], [row, row], [Session("", C, C)], [Session("a", "other", H)]):
            with self.assertRaises(ValueError):
                summary(rows)
        for bad in (False, "29", -1, 65536, 29.5):
            with self.assertRaises(ValueError):
                value({"current_share": bad})

    def test_lab_order_and_pairing(self):
        tags = dict(client="A", server="B", first="x", second="y", pair=1)
        a = dict(tags, slot=1, resumed=False, current_share=4588)
        b = dict(tags, slot=2, resumed=True, current_share=29)
        self.assertEqual(summary(pairs([b, a]))["known_over"], 1)
        self.assertEqual(summary(pairs([a, dict(b, current_share=None)]))["unknown"], 1)
        for cohort in ([a], [b], [a, b, b], [a, dict(b, resumed=False)],
                       [a, dict(b, pair=2)], [dict(a, current_share=None), b]):
            with self.assertRaises(ValueError):
                pairs(cohort)


if __name__ == "__main__":
    unittest.main()
