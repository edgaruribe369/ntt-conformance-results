"""Exact setting-availability checks. A hit means a selected pair is unusable."""
from fractions import Fraction as Q
from itertools import combinations
from math import ceil, gcd
from pathlib import Path
import argparse
import csv
import io
import unittest
from audit import cyclic_blocks, signed_rows


def provision(k, s, r, alpha):
    if not 1 <= s <= k or r < 0 or not 0 < alpha < 1:
        raise ValueError("bad parameters")
    n = (1 << s) * (k//gcd(k,s))
    pairs = n*s//(2*k)
    copies = max(1, ceil(Q(r, pairs)/alpha))
    return n, pairs, copies, copies*n, min(Q(1), Q(r, copies*pairs))


def pair_list(k, s, i):
    pairs=[]
    for b in cyclic_blocks(k,s):
        if i not in b:
            continue
        for row in signed_rows(k,b):
            if row[i] > 0:
                partner=row[:i]+(-1,)+row[i+1:]
                pairs.append((row,partner))
    return pairs


class Availability(unittest.TestCase):
    def test_enumeration(self):
        # Exhaust every possible single or double row outage for these targets.
        for k,s in ((3,1),(3,2),(4,3),(4,4),(6,4)):
            for i in range(k):
                pairs=pair_list(k,s,i)
                allrows=[v for b in cyclic_blocks(k,s) for v in signed_rows(k,b)]
                for r in (1,2):
                    hits=max(sum(x in bad or y in bad for x,y in pairs)
                             for bad in combinations(allrows,r))
                    self.assertEqual(hits,min(len(pairs),r))

    def test_minimal(self):
        for k in range(1,13):
            for s in range(1,k+1):
                for r in (0,1,2,5):
                    for a in (Q(1,20),Q(1,4),Q(2,3)):
                        n,m,c,total,risk=provision(k,s,r,a)
                        self.assertLessEqual(risk,a)
                        if c > 1:
                            self.assertGreater(Q(r,(c-1)*m),a)
                        self.assertEqual(total,n*c)

    def test_application(self):
        rows=[provision(12,s,2,Q(1,20)) for s in range(1,13)]
        self.assertEqual(min(x[3] for x in rows),240)
        self.assertEqual(rows[3],(48,8,5,240,Q(1,20)))


def report():
    f=io.StringIO()
    out=csv.writer(f,lineterminator="\n")
    out.writerow("k s offline limit base_rows pairs copies total_rows worst_hit ideal_scan_20sps".split())
    for s in range(1,13):
        for r in (1,2,5):
            for a in (Q(1,20),Q(1,4)):
                n,m,c,total,risk=provision(12,s,r,a)
                out.writerow((12,s,r,a,n,m,c,total,risk,total/20))
    return f.getvalue()


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    tests=unittest.defaultTestLoader.loadTestsFromTestCase(Availability)
    if not unittest.TextTestRunner(verbosity=2).run(tests).wasSuccessful():
        raise SystemExit(1)
    path=Path(__file__).with_suffix(".csv")
    if args.check:
        assert path.read_text()==report()
    else:
        path.write_text(report(),encoding="utf-8")
