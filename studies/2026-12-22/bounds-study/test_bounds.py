"""Exhaustive finite checks for the request coverage calculator."""
from collections import defaultdict
from io import StringIO
from itertools import product
from pathlib import Path
import subprocess
import sys
import unittest

from bounds import bounds, decide, estimate

HERE = Path(__file__).resolve().parent
HEADER = "stratum,hop,requests,hybrid,unknown\n"


def possibilities(n):
    # One hop. 0=observed classical, 1=observed hybrid,
    # 2=unobserved classical, 3=unobserved hybrid.
    for cells in product(range(4), repeat=n):
        visible = (cells.count(1), cells.count(2) + cells.count(3))
        actual = frozenset(i for i, status in enumerate(cells) if status in (1, 3))
        yield visible, actual


class CoverageTests(unittest.TestCase):
    def test_all_completions(self):
        layouts = margins = 0
        for k, max_n in [(2, 4), (3, 3)]:
            for n in range(1, max_n + 1):
                feasible = defaultdict(set)
                for observations in product(possibilities(n), repeat=k):
                    visible, actual = zip(*observations)
                    feasible[visible].add(len(frozenset.intersection(*actual)))
                    layouts += 1
                for counts, answers in feasible.items():
                    low, high = bounds(n, counts)
                    self.assertEqual(answers, set(range(low, high+1)))
                    margins += 1
        self.assertEqual((layouts, margins), (336208, 1613))

    def test_example(self):
        with (HERE/"example.csv").open() as src:
            self.assertEqual(estimate(src), (100, (90, 95), (90, 90)))
        got = subprocess.check_output([sys.executable, "-B", HERE/"bounds.py",
                                       HERE/"example.csv", "--required", "93"], text=True)
        self.assertEqual(got, (HERE/"result.csv").read_text())

    def test_distinct_strata_with_unknowns(self):
        source = HEADER + ("A,F,2,1,1\nB,F,3,3,0\n"
                           "B,B,3,0,1\nA,B,2,2,0\n")
        self.assertEqual(estimate(StringIO(source)), (5,(1,3),(1,3)))
        self.assertEqual(bounds(7, [(0,7),(0,7)]), (0,7))

    def test_threshold(self):
        self.assertEqual(decide((90,95),90), "MEETS")
        self.assertEqual(decide((90,95),95), "UNRESOLVED")
        self.assertEqual(decide((90,95),96), "BELOW")

    def test_invalid(self):
        for data in ["", "A,F,0,0,0", "A,F,10,9,2", "A,F,10,1,-1",
                     "A,F,2,1,0\nA,B,3,1,0", "A,F,2,1,0\nA,F,2,1,0",
                     "A,F,2,1,0\nA,B,2,0,0\nB,F,2,1,0", ",F,1,1,0"]:
            with self.subTest(data=data), self.assertRaises(ValueError):
                estimate(StringIO(HEADER + data))


if __name__ == "__main__":
    unittest.main()
