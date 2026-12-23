"""Exact finite checks of balanced two-read catalogs, using Python 3.10+.

Run python3 -B audit.py -v --write-csv. Indices in the code start at zero.
The CSV lists axes from one. The minimum is conditional on the equality
structure proved in the paper. This program does not prove that structure.
"""
import argparse
import csv
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd
from pathlib import Path
import unittest


def cyclic_blocks(k, s):
    """Use all distinct translates of a length-s interval at stride gcd(k,s)."""
    return [tuple(sorted((start + j) % k for j in range(s)))
            for start in range(0, k, gcd(k, s))]


def signed_rows(k, block):
    """Store integer numerators. Divide by sqrt(len(block)) for physical rows."""
    for signs in product((-1, 1), repeat=len(block)):
        row = [0] * k
        for i, sign in zip(block, signs):
            row[i] = sign
        yield tuple(row)


def audit_catalog(k, s):
    blocks = cyclic_blocks(k, s)
    B = k // gcd(k, s)
    # Each axis must appear in B*s/k blocks, even with repeated supports.
    if len(blocks) != B or B != next(b for b in range(1, k+1) if b*s % k == 0):
        raise AssertionError("minimum divisible block count")
    by_axis = [0] * k
    for block in blocks:
        if len(set(block)) != s:
            raise AssertionError("repeated axis")
        rows = set(signed_rows(k, block))
        if len(rows) != 2**s:
            raise AssertionError("incomplete sign set")
        for x in rows:
            if sum(t*t for t in x) != s:
                raise AssertionError("row exceeds or misses the energy budget")
            for i in block:
                y = x[:i] + (-x[i],) + x[i+1:]
                # Coefficients sqrt(s)*(u,v)/2. With rows x,y over sqrt(s)
                # the resulting signal row is (u*x+v*y)/2.
                u, v = x[i], -x[i]
                if y not in rows or u + v != 0 or x == y:
                    raise AssertionError("partner or offset cancellation")
                if any(u*a + v*b != 2*(i == j) for j, (a, b) in enumerate(zip(x, y))):
                    raise AssertionError("signal cancellation")
                if s*(u*u + v*v) != 2*s:  # four times the squared gain
                    raise AssertionError("noise gain")
                by_axis[i] += 1
    n, p = B * 2**s, Q(s, k)
    # Uniform first row among active rows. The flip is a fixed-point-free
    # involution, so the second row has exactly the same marginal law.
    if any(count != n*p or count % 2 or Q(1, count) != 1/(p*n)
           for count in by_axis):
        raise AssertionError("endpoint exposure")
    return dict(k=k, s=s, p=p, min_blocks=B, min_rows=n,
                rows_per_axis=by_axis[0], pairs_per_axis=by_axis[0]//2,
                max_oriented_endpoint=Q(1, by_axis[0]), mean_gain=Q(s, 2),
                blocks_one_based=" | ".join(" ".join(str(i+1) for i in block)
                                            for block in blocks))


def candidate_supports(roots, s):
    """Equality energies and all supports filling exactly one energy unit."""
    k = len(roots)
    if not (1 <= s <= k <= 5) or any(type(w) is not int or w <= 0 for w in roots):
        raise ValueError("use positive integer square roots and 1 <= s <= k <= 5")
    energy = tuple(Q(k*w, s*sum(roots)) for w in roots)
    allowed = [b for n in range(1, k+1) for b in combinations(range(k), n)
               if sum(energy[i] for i in b) == 1]
    return energy, allowed


def fractional_supports(roots, s):
    """Return {support: mass} or None. Small exact convex-hull membership test.

    All allowed incidence vectors lie on the hyperplane energy dot x = 1.
    By Caratheodory, at most k affinely independent columns suffice. Try each
    such subset and solve its augmented linear system by rational elimination.
    """
    k = len(roots)
    _, allowed = candidate_supports(roots, s)
    for r in range(1, min(k, len(allowed)) + 1):
        for cols in combinations(allowed, r):
            a = [[Q(1)] * (r + 1)]  # masses sum to 1
            for i in range(k):
                a.append([Q(int(i in b)) for b in cols] + [Q(s, k)])
            for j in range(r):
                pivot = next((i for i in range(j, k+1) if a[i][j]), None)
                if pivot is None:
                    break  # dependent columns
                a[pivot], a[j] = a[j], a[pivot]
                a[j] = [v/a[j][j] for v in a[j]]
                for i in range(k+1):
                    if i != j and a[i][j]:
                        a[i] = [x-a[i][j]*y for x, y in zip(a[i], a[j])]
            else:
                if all(row[-1] == 0 for row in a[r:]) and all(row[-1] >= 0 for row in a[:r]):
                    return {b: a[j][-1] for j, b in enumerate(cols) if a[j][-1]}
    return None


class Audit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.records = [audit_catalog(k, s) for k in range(1, 13) for s in range(1, k+1)]

    def test_all_78_catalogs(self):
        self.assertEqual(len(self.records), 78)
        for rec in self.records:
            k, s = rec["k"], rec["s"]
            self.assertEqual(rec["min_rows"], (k // gcd(k, s)) * 2**s)
            self.assertEqual(rec["mean_gain"], Q(s, 2))

    def test_nonpartition(self):
        self.assertEqual(cyclic_blocks(6, 4),
                         [(0, 1, 2, 3), (2, 3, 4, 5), (0, 1, 4, 5)])
        rec = next(r for r in self.records if r["k"] == 6 and r["s"] == 4)
        self.assertEqual((rec["min_rows"], rec["rows_per_axis"], rec["pairs_per_axis"],
                          rec["max_oriented_endpoint"], rec["mean_gain"]),
                         (48, 32, 16, Q(1, 32), 2))

    def test_weighted_empty_support_list(self):
        roots = (1, 2, 4)
        self.assertEqual(candidate_supports(roots, 2), ((Q(3,14), Q(6,14), Q(12,14)), []))
        self.assertIsNone(fractional_supports(roots, 2))

    def test_weighted_nonempty_but_unbalanced(self):
        roots = (1, 1, 2, 4)
        # Every candidate contains the last coordinate, whose target is 3/4.
        self.assertEqual(candidate_supports(roots, 3)[1], [(2, 3), (0, 1, 3)])
        self.assertIsNone(fractional_supports(roots, 3))

    def test_weighted_feasible(self):
        # Includes a case with supports of sizes one and three.
        for roots, s in [((1, 2, 1, 2), 2), ((1, 1, 1, 3), 2), ((1, 1, 1), 2)]:
            mix = fractional_supports(roots, s)
            self.assertIsNotNone(mix)
            self.assertEqual(sum(mix.values()), 1)
            self.assertTrue(all(q > 0 for q in mix.values()))
            for i in range(len(roots)):
                self.assertEqual(sum(q for b, q in mix.items() if i in b), Q(s, len(roots)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-v", "--verbose", action="store_true")
    parser.add_argument("--write-csv", action="store_true", help="regenerate supports.csv")
    options = parser.parse_args()
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(Audit)
    result = unittest.TextTestRunner(verbosity=2 if options.verbose else 1).run(suite)
    if not result.wasSuccessful():
        raise SystemExit(1)
    rows = Audit.records
    print("catalogs:", len(rows), "rows:", sum(r["min_rows"] for r in rows),
          "oriented reads:", sum(r["k"] * r["rows_per_axis"] for r in rows))
    if options.write_csv:
        with Path(__file__).with_name("supports.csv").open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
