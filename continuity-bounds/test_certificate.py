# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from collections import Counter
import json
from pathlib import Path
import unittest

from certificate import verify
from energy import DATA_SHA, SOURCE, transitions
from flow import bounds
from sharp import roster
from tiers import verify_tiers

HERE = Path(__file__).parent


def load(name):
    return json.loads((HERE / name).read_bytes())


class Certificates(unittest.TestCase):
    def test_archived_mondays(self):
        summary = load("weekly.json")
        self.assertEqual((summary["source"],summary["sha256"]), (SOURCE, DATA_SHA))
        for step, expected in [(1, (2849,4297,4319,2,60)),(2,(1324,2139,2145,0,65)),
                               (5,(433,793,794,0,68)), (10,(159,326,326,0,72))]:
            row = next(r for r in summary["results"] if r["weekday"]==0 and r["step"]==step)
            result = verify(load(f"certificate-{step}.json"))
            self.assertTrue(result["exact"])
            self.assertEqual(result, {key:row[key] for key in result})
            self.assertEqual((result["minimum"],result["ceiling"],result["pointwise"],
                              *result["ranges"][20//step-1][1:]),expected)

    def test_summary_arithmetic(self):
        rows = load("weekly.json")["results"]
        self.assertEqual(len(rows),28)
        for step,gaps in [(1,[22,14,8,1,8,15,23]),(2,[6,5,4,2,7,7,9]),
                          (5,[1,0,1,0,1,2,1]),(10,[0,0,1,0,0,0,0])]:
            subset = sorted([r for r in rows if r["step"]==step], key=lambda r:r["weekday"])
            self.assertEqual([r["weekday"] for r in subset], list(range(7)))
            self.assertEqual([r["pointwise"]-r["ceiling"] for r in subset],gaps)
            for r in subset:
                self.assertEqual(r["attainable"],r["ceiling"])
                self.assertEqual(sum(v[2] for v in r["ranges"]),r["pointwise"])
                self.assertEqual(sum(v[1] for v in r["ranges"]),r["minimum"])
                self.assertTrue(r["minimum"]<=r["observed"]<=r["ceiling"])

    def test_two_steps(self):
        tables = load("certificate-1.json")["tables"]
        c = load("tiers.json")
        self.assertEqual(verify_tiers(tables,c), [(67,60),(68,59),(69,58),(70,57)])
        c["rosters"].pop()
        with self.assertRaises(ValueError):
            verify_tiers(tables,c)

    def test_invalid_witness_or_bound(self):
        c = load("certificate-10.json")
        c["paths"][0][0]+=1
        with self.assertRaisesRegex(ValueError, "Primal"):
            verify(c)
        c = load("certificate-10.json")
        c["prices"]=[[0]*len(row) for row in c["tables"]]
        with self.assertRaisesRegex(ValueError, "Price"):
            verify(c)

    def test_equal_curve_different_histories(self):
        for values in [[6,3,2],[12,6,4,3],[11,8,6,4,3]]:
            for parallel in [True,False]:
                x=roster(values,parallel=parallel)
                y=list(zip(*(sorted(col,reverse=True) for col in zip(*x))))
                self.assertEqual(list(map(Counter,zip(*x))),list(map(Counter,zip(*y))))
                tx,ty=transitions(x),transitions(y)
                self.assertNotEqual(tx,ty)
                self.assertEqual(sum(map(min,y)),sum(values))
                self.assertLess(max(i*v for i,v in enumerate(values,1)),sum(values))
                for t in range(1,1+max(values)):
                    self.assertEqual(bounds(tx,t)[1],bounds(ty,t)[1])


if __name__ == "__main__":
    unittest.main()
