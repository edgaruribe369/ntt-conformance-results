"""Hard read budgets for finite majority. Standard library, Python 3.11+.

python3 -B caps.py --check -v    run tests and compare caps.csv
python3 -B caps.py --write-csv   run tests and regenerate caps.csv
"""
import argparse
import csv
from fractions import Fraction as Q
from io import StringIO
from itertools import product
from pathlib import Path
import unittest

from majority import Design, Policy, Problem
from study import number, percentiles, sample_law

CAPS = (1, 15, 16, 17, 23, 31, 40, 50, 51, 52, 53, 54, 55, 59, 63,
        65, 75, 85, 95, 97, 99, 100, 101, 103, 105, 109, 115, 125, 127)


class CappedProblem(Problem):
    """Same two boundary populations as Problem, with forced stopping at cap."""

    def __init__(self, n, d, cap):
        super().__init__(n, d)
        if type(cap) is not int or not 0 <= cap <= n:
            raise ValueError("read cap must be an integer from 0 to n")
        self.cap = cap
        # Beyond the natural decision horizon the fixed error stays zero.
        self.fixed = self.fixed[:cap+1]
        self.floor = Q(self.fixed[-1], self.scale)
        # Keep the inherited fixed-length comparison within the same horizon.
        self.hull = []
        for t, e in enumerate(self.fixed):
            if self.hull and e == self.hull[-1][1]:
                continue
            while len(self.hull) >= 2:
                i, x = self.hull[-2]
                j, y = self.hull[-1]
                if (y-x)*(t-j) < (e-y)*(j-i):
                    break
                self.hull.pop()
            self.hull.append((t, e))

    def fixed_design(self, target):
        if not self.floor <= target <= Q(1, 2):
            raise ValueError("target outside the feasible interval")
        if target == Q(1, 2):
            return 0, 0, 0, Q(0), Q(0)
        return super().fixed_design(target)

    def solve(self, cost, late=False):
        if self.cap >= len(self.rows):
            return super().solve(cost, late)
        if cost < 0:
            raise ValueError("nonnegative price required")
        key = cost, late
        if key in self._memo:
            return self._memo[key]
        p, q = cost.numerator, cost.denominator
        cuts = [-1]*(self.n+1)
        # Each terminal prefix incurs the smaller completion count, no
        # further reads. The last pair represents an already certain sign.
        child = [(err, 0) for err, *_ in self.rows[self.cap]] + [(0, 0)]
        for t in range(self.cap-1, -1, -1):
            out = []
            stopped = False
            for j, (err, mass, left, right) in enumerate(self.rows[t]):
                e0, t0 = child[left]
                e1, t1 = child[right]
                e, reads = e0+e1, mass+t0+t1
                gain = (err-e)*q - reads*p
                if gain > 0 or (late and gain == 0):
                    if stopped:
                        raise AssertionError("continuation is not a lead interval")
                    cuts[t] = 2*j+t%2
                    out.append((e, reads))
                else:
                    stopped = True
                    out.append((err, 0))
            child = out + [(0, 0)]
        e, reads = child[0]
        answer = Policy(Q(e, self.scale), Q(reads, self.scale), tuple(cuts))
        self._memo[key] = answer
        return answer

    def design(self, target):
        if not self.floor <= target <= Q(1, 2):
            raise ValueError("target outside the feasible interval")
        if target == self.floor:
            # At price zero, stopping on indifference minimizes reads among
            # all designs attaining the smallest possible error.
            pol = self.solve(Q(0), late=False)
            return Design(Q(0), pol, pol, Q(0))
        if target == Q(1, 2):
            pol = self.solve(Q(1))
            return Design(Q(1), pol, pol, Q(0))
        return super().design(target)


def decide(n, read, design, rng):
    """Return (majority label 0 or 1, number of actual calls to read).

    read(i) supplies bit i of a fixed population, for 0 <= i < n. rng must
    implement uniform randrange(stop). The policy is drawn once, and partial
    Fisher-Yates sampling visits distinct positions only while continuing.
    """
    if type(n) is not int or n <= 0 or n % 2 == 0:
        raise ValueError("expected a positive odd population size")
    if any(len(p.threshold) != n+1 or p.threshold[-1] != -1
           for p in (design.early, design.late)):
        raise ValueError("policy horizon does not match n")
    w = design.late_probability
    if not 0 <= w <= 1:
        raise ValueError("invalid policy probability")
    late = w == 1 or (w > 0 and rng.randrange(w.denominator) < w.numerator)
    policy = design.late if late else design.early
    slots, lead = {}, 0
    for t, cut in enumerate(policy.threshold):
        if abs(lead) > cut:
            return (rng.randrange(2) if lead == 0 else int(lead > 0)), t
        end = n-t-1
        j = rng.randrange(end+1)
        index = slots.get(j, j)
        if j != end:
            slots[j] = slots.get(end, end)
        slots.pop(end, None)
        bit = read(index)
        if type(bit) not in (bool, int) or bit not in (0, 1):
            raise ValueError("read must return a binary digit")
        lead += 2*bit-1
    raise AssertionError("policy did not stop")


def report():
    out = StringIO(newline="")
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(("n", "d", "target", "cap", "floor", "floor_exact", "feasible",
                     "error", "expected_reads", "p95", "p99", "max_reads",
                     "mean_exact", "price_exact", "late_probability_exact"))
    target = Q(1, 100)
    for d, cap in product((13, 31, 63), CAPS):
        problem = CappedProblem(127, d, cap)
        feasible = problem.floor <= target
        row = [127, d, number(target), cap, number(problem.floor), str(problem.floor),
               int(feasible)]
        if feasible:
            design = problem.design(target)
            law = sample_law(problem, design, d)
            if law != sample_law(problem, design, -d):
                raise AssertionError("boundary laws differ")
            err, mean, pmf = law
            _, p95, p99, actual = percentiles(pmf)
            if err != target or mean != design.mean or actual > cap:
                raise AssertionError("forward count disagrees with design")
            row += [number(err), number(mean), p95, p99, actual, str(mean),
                    str(design.cost), str(design.late_probability)]
        else:
            row += [""]*8
        writer.writerow(row)
    return out.getvalue().encode("ascii")


def tree(words, cap, cost, depth=0):
    """Unfold the full prefix tree, minimizing (error + cost*reads, reads)."""
    if not words:
        return Q(0), 0
    ones = sum(sum(w)*2 > len(w) for w in words)
    stop = Q(min(ones, len(words)-ones)), 0
    if depth == cap:
        return stop
    x, y = [tree([w for w in words if w[depth] == bit], cap, cost, depth+1)
            for bit in (0, 1)]
    return min(stop, (x[0]+y[0]+cost*len(words), x[1]+y[1]+len(words)))


class Checks(unittest.TestCase):
    def test_unfolded_tree_and_floor(self):
        for n in (1, 3, 5, 7):
            for d in range(1, n+1, 2):
                words = [w for w in product((0, 1), repeat=n) if abs(2*sum(w)-n) == d]
                for cap in range(n+1):
                    p = CappedProblem(n, d, cap)
                    low, reads = tree(words, cap, Q(0))
                    self.assertEqual(p.floor, low/len(words))
                    floor_design = p.design(p.floor)
                    self.assertEqual(floor_design.mean, Q(reads, len(words)))
                    self.assertEqual(p.design(Q(1, 2)).mean, 0)
                    if p.floor > 0:
                        with self.assertRaises(ValueError):
                            p.design(p.floor/2)
                    for eps in (p.floor, (p.floor+Q(1, 2))/2, Q(1, 2)):
                        rule = p.design(eps)
                        value, _ = tree(words, cap, rule.cost)
                        self.assertEqual(value/len(words), eps+rule.mean*rule.cost)
                        self.assertLessEqual(rule.mean, p.fixed_design(eps)[-1])
                        for m in range(d, n+1, 2):
                            error, mean, pmf = sample_law(p, rule, m)
                            self.assertLessEqual(error, eps)
                            self.assertLessEqual(mean, rule.mean)
                            self.assertFalse(any(pmf[cap+1:]))
                            if m == d:
                                self.assertEqual((error, mean), (eps, rule.mean))

    def test_natural_horizon(self):
        for n, d in ((7, 1), (9, 5), (17, 17)):
            base = Problem(n, d)
            for cap in (n-d+1, n):
                p = CappedProblem(n, d, cap)
                for eps in (Q(0), Q(1, 100), Q(1, 4)):
                    self.assertEqual(p.design(eps), base.design(eps))

    def test_first_feasible_caps(self):
        eps = Q(1, 100)
        for d, first in ((13, 101), (31, 53), (63, 17)):
            previous = CappedProblem(127, d, first-1)
            with self.assertRaises(ValueError):
                previous.design(eps)
            p = CappedProblem(127, d, first)
            self.assertEqual(p.fixed_design(eps)[0], first)
            a, b = p.design(eps), CappedProblem(127, d, first+1).design(eps)
            self.assertEqual(a.mean, b.mean)
            self.assertEqual(a.error, eps)
            self.assertEqual(percentiles(sample_law(p, a, d)[2])[-1], first)
            self.assertLess(a.mean, first)

    def test_lazy_callback_exact_law(self):
        # Explore every choice the random generator can make. The first
        # mixture draw can be compressed into just the two policy branches.
        class Choice(Exception):
            pass

        class Tape:
            def __init__(self, values):
                self.values = iter(values)

            def randrange(self, end):
                try:
                    return next(self.values)
                except StopIteration:
                    raise Choice(end) from None

        for d, cap in ((1, 4), (3, 3), (5, 1), (1, 0)):
            p = CappedProblem(5, d, cap)
            for target in (p.floor, (p.floor+Q(1, 2))/2):
                rule = p.design(target)
                w = rule.late_probability
                for margin in (d, -d):
                    pop = [int(i < (5+margin)//2) for i in range(5)]
                    pmf, error = [Q(0)]*6, Q(0)
                    pending = [((), Q(1))]
                    while pending:
                        draws, mass = pending.pop()
                        seen = []
                        def read(i):
                            self.assertTrue(0 <= i < 5 and i not in seen)
                            seen.append(i)
                            return pop[i]
                        try:
                            bit, used = decide(5, read, rule, Tape(draws))
                        except Choice as exc:
                            k = exc.args[0]
                            if not draws and 0 < w < 1:
                                self.assertEqual(k, w.denominator)
                                pending.extend([((w.numerator-1,), w), ((w.numerator,), 1-w)])
                            else:
                                pending.extend((draws+(j,), mass/k) for j in range(k))
                            continue
                        self.assertEqual(used, len(seen))
                        self.assertLessEqual(used, cap)
                        pmf[used] += mass
                        error += mass*(bit != int(margin > 0))
                    expected = sample_law(p, rule, margin)
                    self.assertEqual((error, tuple(pmf)), (expected[0], expected[2]))

    def test_reader_rejects_bad_input(self):
        import random
        rng = random.Random(3)
        rule = CappedProblem(5, 3, 3).design(Q(0))
        with self.assertRaises(ValueError):
            decide(3, lambda i: 0, rule, rng)
        with self.assertRaises(ValueError):
            decide(5, lambda i: 2, rule, rng)
        for cap in (-1, 6, 1.5):
            with self.assertRaises(ValueError):
                CappedProblem(5, 1, cap)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write-csv", action="store_true")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()
    tests = unittest.defaultTestLoader.loadTestsFromTestCase(Checks)
    if not unittest.TextTestRunner(verbosity=2 if args.verbose else 1).run(tests).wasSuccessful():
        raise SystemExit(1)
    if args.check or args.write_csv:
        path = Path(__file__).with_name("caps.csv")
        data = report()
        if args.write_csv:
            path.write_bytes(data)
        elif not path.is_file() or path.read_bytes() != data:
            raise SystemExit("caps.csv missing or differs from recomputed data")
        print("wrote" if args.write_csv else "checked", path.name,
              len(data.splitlines())-1, "rows")
