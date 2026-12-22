"""Exhaustive small cases compared to literal label completion and row bijections."""
import csv
from itertools import permutations, product
from pathlib import Path
import tempfile
import unittest

from pqaudit.linkage import analyze, read_tables

HERE = Path(__file__).resolve().parent


def table(a, b):
    return tuple(sum(x == u and y == v for x, y in zip(a, b))
                 for u, v in product("HXU", repeat=2))


def concrete(values):
    return list(product(*(tuple("HX") if value == "U" else (value,) for value in values)))


def possibilities(a, b, split):
    n = len(a)
    sets = [set() for _ in range(n + 1)]
    first, second = concrete(a), concrete(b)
    for perm in permutations(range(n)):
        if any((i < split) != (j < split) for i, j in enumerate(perm)):
            continue
        cost = sum(i != j for i, j in enumerate(perm))
        for left in first:
            for right in second:
                sets[cost].add(sum(left[i] == "H" and right[j] == "H"
                                   for i, j in enumerate(perm)))
    for k in range(n):
        sets[k+1].update(sets[k])
    return sets


class LinkageTests(unittest.TestCase):
    def test_small_cohorts(self):
        # One stratum up to n=4, plus two disjoint strata of size 2 each.
        total = 0
        for n, split in ((1,1), (2,2), (3,3), (4,4), (4,2)):
            for values in product("HXU", repeat=2*n):
                a, b = values[:n], values[n:]
                tables = [table(a[:split], b[:split])]
                if split < n:
                    tables.append(table(a[split:], b[split:]))
                outcomes = possibilities(a, b, split)
                for target in range(n + 1):
                    initial = None
                    labels = []
                    for k, counts in enumerate(outcomes):
                        decisions = {c >= target for c in counts}
                        if len(decisions) == 2:
                            label = "UNRESOLVED"
                            if initial is None:
                                initial = k
                        else:
                            label = "MEETS" if True in decisions else "BELOW"
                        labels.append(label)
                    for k, counts in enumerate(outcomes):
                        result = analyze(tables, target, k)
                        self.assertEqual(set(range(result["lower"], result["upper"]+1)), counts)
                        self.assertEqual(result["decision"], labels[k])
                        self.assertEqual(result["first_ambiguous_budget"], initial)
                total += 1
        self.assertEqual(total, 13941)

    def test_decision_edges(self):
        for file, budget, bounds, label, edge in (
            ("aligned", 41, (930,950), "MEETS", 42),
            ("aligned", 42, (929,950), "UNRESOLVED", 42),
            ("separated", 59, (900,929), "BELOW", 60),
            ("separated", 60, (900,930), "UNRESOLVED", 60),
            ("strata", 1000, (900,900), "BELOW", None),
        ):
            data = read_tables(HERE / (file+".csv"))
            r = analyze(data, 930, budget)
            self.assertEqual((r["lower"],r["upper"]), bounds)
            self.assertEqual((r["decision"],r["first_ambiguous_budget"]), (label,edge))

    def test_unknowns_and_misalignment(self):
        # 930 confirmed on both, 10 unknown on one hop, 60 confirmed on neither.
        r = analyze([(930,0,10,0,60,0,0,0,0)], 930, 2)
        self.assertEqual((r["lower"],r["upper"],r["first_ambiguous_budget"]), (929,940,2))

    def test_invalid(self):
        good = [(1,0,0,0,0,0,0,0,0)]
        for tables, required, budget in [
            ([], 1, 0), ([(0,)*9], 0, 0), ([(1,)*8], 1, 0),
            ([(-1,)*9], 0, 0), ([(1.0,)*9], 0, 0), ([(True,)*9], 0, 0),
            (good, -1, 0), (good, 2, 0), (good, 1, 2), (good, 1, -1), (good, 1, True)
        ]:
            with self.assertRaises(ValueError):
                analyze(tables, required, budget)

    def test_duplicate_or_malformed_csv(self):
        src = (HERE/"aligned.csv").read_text()
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)/"counts.csv"
            for bad in (src + src.splitlines()[1],src.replace("all,",","),
                        src.replace("950","9_50"),src.replace("HH","H0"),src.rstrip()+",0"):
                tmp.write_text(bad)
                with self.assertRaises((ValueError, csv.Error)):
                    list(read_tables(tmp))


if __name__ == "__main__":
    unittest.main()
