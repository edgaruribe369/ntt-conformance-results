# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Product-level comparisons and checks of the archived evidence."""
from pathlib import Path
from itertools import product
import json
from tempfile import TemporaryDirectory
import unittest

from independent.generate import generate
from benchmark import pins
from challenge import mapped
from cohorts import compare, summarize
from release_gate import assess, histogram, measure

ROOT = Path(__file__).resolve().parent


class ProductChecks(unittest.TestCase):
    def test_worker_and_mapping(self):
        with TemporaryDirectory() as d:
            target = Path(d)/"data"
            generate(target,2)
            expected = pins(target)
            a = mapped(target,expected)
            for chunk in (4096,65549,262144):
                self.assertEqual(a,measure(target,expected,chunk,parallel=True))
            for name in ("reference","candidate"):
                with self.assertRaises(ValueError):
                    measure(target,{**expected,name:"0"*64},parallel=True)

    def test_sharp_envelope(self):
        for n, size in product(range(1,5),range(1,6)):
            for h in range(size):
                possible = {}
                for v in product(range(size+1),repeat=n):
                    possible.setdefault(sum(v),set()).add(sum(a>h for a in v))
                for total,counts in possible.items():
                    lo = max(0,-(-(total-n*h)//(size-h)))
                    hi = min(n,total//(h+1))
                    self.assertEqual(counts,set(range(lo,hi+1)))

    def test_breakpoints(self):
        data = json.loads((ROOT/"analysis.json").read_bytes())
        for name,n,counts in (("small",18,[231,129,6]),("qwen4",5,[182,176,115])):
            rows = data[name]
            self.assertEqual(len(rows),n)
            g = summarize(rows)
            self.assertEqual(data["groups"][name],g)
            self.assertEqual([g["arms"][k]["below"]["990000"] for k in
                             ("row","column","fp16")],counts)
            # Direct ordinal comparison for equal-length examples.
            for x in rows:
                a,b = [x["profiles"][k][0] for k in ("row","column")]
                def ordered(p):
                    return sorted(d for size,d,freq in p["classes"] for _ in range(freq))
                left,right = ordered(a),ordered(b)
                less = any(j<i for i,j in zip(left,right))
                more = any(j>i for i,j in zip(left,right))
                self.assertEqual(compare(a,b),"cross" if less and more else "fewer" if less else
                                 "more" if more else "tie")

    def test_existence_of_reversal(self):
        sizes = [192]*96
        spread = histogram(sizes,[1]*96)
        clustered = histogram(sizes,[2]*48+[0]*48)
        self.assertEqual(assess(spread)["global_floor_ppm"],assess(clustered)["global_floor_ppm"])
        self.assertEqual(assess(clustered)["examples_below_target"],48)
        self.assertEqual(compare(spread,clustered),"cross")


if __name__=="__main__":
    unittest.main()
