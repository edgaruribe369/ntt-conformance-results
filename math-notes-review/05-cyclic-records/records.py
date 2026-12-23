"""Finite cyclic transition records. Python 3.10+, no external dependencies.

python3 -B records.py --write-csv    regenerate the tables after testing
python3 -B records.py --check -v     test and compare all tables, read-only

Uniform indexed length n=k*m source words avoid cyclic 11. Record bit i is
the difference modulo two of source bits i and i+k. All model counts and
threshold decisions use integers. Decimal columns are for presentation.
"""
import argparse
import csv
from collections import Counter
from functools import lru_cache
from io import StringIO
from math import comb, exp, expm1, prod, sqrt
from pathlib import Path
import unittest

LAGS = (8, 16, 32, 64, 128, 256, 512, 1024)
BETA = 2 / (((1 + sqrt(5)) / 2) * sqrt(5))


@lru_cache(maxsize=None)
def fibonacci(n):
    """Return F_0 through F_n."""
    f = [0, 1]
    while len(f) <= n:
        f.append(f[-1] + f[-2])
    return f


def lucas(n):
    """L_n by fast doubling of (F_n, F_{n+1})."""
    a, b = 0, 1
    for bit in bin(n)[2:]:
        c, d = a*(2*b-a), a*a+b*b
        a, b = (c, d) if bit == '0' else (d, c+d)
    return 2*b - a


def joint_base(k, selected):
    """For a nonempty selection, count choices per period between forced zeros."""
    f = fibonacci(k+1)
    zeros = sorted({(i+d) % k for i in selected for d in (-1, 1)})
    return prod(f[b-a+1] for a, b in zip(zeros, zeros[1:] + [zeros[0]+k]))


def singleton_pgf(k, m, b):
    """Integer numerator/denominator for E[(1-1/b)^N], b=1 or 2.

    N counts flippable singletons. Use -z D'(z)/D(z) after the substitution
    z -> b*z to clear denominators. See README for the gap enumeration.
    """
    f, a = fibonacci(k+1), 2**m
    h = [0, 0] + [b**(j-1)*f[j-1]**m for j in range(2, k+1)]
    d = [1, 1] + [a*h[j] + (a-1)*h[j-1] for j in range(2, k+1)]
    g = [0]
    for j in range(1, k+1):
        g.append(-j*d[j] - sum(d[i]*g[j-i] for i in range(1, j)))
    denom = b**k * lucas(k*m)
    return denom + g[k], denom


def bounds(k, m, run_total, pair_total):
    """run_total includes the full complement, pair_total counts unordered pairs."""
    total = lucas(k*m)
    one = k*(2*fibonacci(k+1)[k-1])**m
    lo = max(0, (one-pair_total)/total, one*one/((one+2*pair_total)*total))
    lam = k * BETA**m
    return dict(k=k, m=m, n=k*m, S1=one/total, S2=pair_total/total,
                longer_or_complement_sum=(run_total-one)/total,
                ambiguity_lower=lo, ambiguity_upper=min(1, run_total/total),
                poisson_mean=lam, poisson_ambiguity=-expm1(-lam),
                poisson_map=exp(-lam/2))


def finite_counts(k, last):
    """Integer sums for m=1,...,last. Reuse powers across successive m."""
    f = fibonacci(k+1)
    bases = [2*f[k-s] for s in range(1, k)]
    # Count unordered pairs by the shorter of the two circular distances.
    pairs = [(joint_base(k, (0, d)), k//2 if 2*d == k else k)
             for d in range(1, k//2+1)]
    r, p = [1]*len(bases), [1]*len(pairs)
    for m in range(1, last+1):
        r = [x*y for x, y in zip(r, bases)]
        p = [x*y for x, (y, _) in zip(p, pairs)]
        runs = k*sum(r) + (2 if k*m % 2 == 0 else 0)
        yield m, runs, sum(x*w for x, (_, w) in zip(p, pairs))


def cyclic_words(n):
    """Generate every indexed cyclic word once. Bit i is stored at weight 2^i."""
    ends_zero, ends_one = [0], [1]
    for i in range(1, n):
        ends_zero, ends_one = ends_zero + ends_one, [x | (1 << i) for x in ends_zero]
    yield from ends_zero
    yield from (x for x in ends_one if x & 1 == 0)


def record(x, n, k):
    return x ^ ((x >> k) | ((x & ((1 << k)-1)) << (n-k)))


def admissible(x, n):
    return not (x & ((x >> 1) | ((x & 1) << (n-1))))


def run_starts(x, k, m):
    """Bit masks of admissible flip starts by length, then complement flag.

    The exterior neighbors must be zero, and each internal edge must alternate.
    Fold the m copies by AND so each test holds throughout the record.
    """
    full = (1 << k)-1
    step = x ^ ((x >> 1) | ((x & 1) << (k*m-1)))
    zero = alternating = full
    for _ in range(m):
        zero &= ~x
        alternating &= step
        x >>= k
        step >>= k
    allowed = ((zero << 1) & full) | (zero >> (k-1))
    for s in range(1, k):
        right = (zero >> s) | ((zero << (k-s)) & full)
        yield allowed & right
        allowed &= (alternating >> (s-1)) | ((alternating << (k-s+1)) & full)
    yield int(alternating == full)


def enumerate_small(k, m):
    """Count labels directly, independently of the characterization by runs."""
    n = k*m
    words = list(cyclic_words(n))
    fibers = Counter(record(x, n, k) for x in words)
    hist = Counter(fibers.values())
    singles = Counter()
    starts = [0]*k
    for x in words:
        masks = list(run_starts(x, k, m))
        if any(masks) != (fibers[record(x, n, k)] > 1):
            raise AssertionError((k, m, x, "run criterion failed"))
        singles[masks[0].bit_count()] += 1
        for j, mask in enumerate(masks):
            starts[j] += mask.bit_count()
    return hist, singles, starts


def small_cases():
    for n in range(2, 25):
        for k in range(2, n+1):
            if n % k == 0:
                yield k, n//k


@lru_cache(maxsize=1)
def small():
    return {(k, m): enumerate_small(k, m) for k, m in small_cases()}


def exact():
    for (k, m), (hist, singles, starts) in small().items():
        t = lucas(k*m)
        _, runs, pairs = list(finite_counts(k, m))[-1]
        row = bounds(k, m, runs, pairs)
        yield dict(**row, words=t, distinct_records=sum(hist.values()),
                   ambiguous_words=t-hist[1], ambiguity=(t-hist[1])/t,
                   map_success=sum(hist.values())/t, largest_fiber=max(hist),
                   singleton_union=(t-singles[0])/t,
                   singleton_proxy=sum(c*2.0**(-r) for r, c in singles.items())/t)


def histograms():
    for (k, m), (hist, singles, _) in small().items():
        for r, c in sorted(hist.items()):
            yield dict(k=k, m=m, statistic="fiber_size", value=r,
                       records=c, words=c*r)
        for r, c in sorted(singles.items()):
            yield dict(k=k, m=m, statistic="flippable_singletons", value=r,
                       records="", words=c)


@lru_cache(maxsize=1)
def grid():
    rows, cuts = [], []
    for k in LAGS:
        pending = {3, 6, 9}
        previous = None
        for m, runs, pairs in finite_counts(k, 48):
            total = lucas(k*m)
            row = bounds(k, m, runs, pairs)
            one = k*(2*fibonacci(k+1)[k-1])**m
            for exponent in sorted(pending):
                scale = 10**exponent
                if scale*runs > total:
                    # The upper bound fails. Prove the actual probability fails
                    # too, by Bonferroni or the second moment, at EVERY earlier m.
                    if (scale*(one-pairs) <= total and
                            scale*one*one <= total*(one+2*pairs)):
                        raise AssertionError(f"undecided at {k=}, {m=}, {scale=}")
                    continue
                cuts.append(dict(k=k, target=f"1e-{exponent}", first_m=m, n=k*m,
                                 previous_lower=previous["ambiguity_lower"],
                                 previous_upper=previous["ambiguity_upper"],
                                 upper=row["ambiguity_upper"],
                                 lower=row["ambiguity_lower"]))
                pending.remove(exponent)
            previous = row
            if m >= 2:
                rows.append(row)
        if pending:
            raise AssertionError(f"extend search for k={k}")
    return rows, cuts


def singleton():
    """Exact finite singleton union and proxy, with a certified MAP interval."""
    for row in grid()[0]:
        k, m = row["k"], row["m"]
        if k > 128:
            continue
        empty, t = singleton_pgf(k, m, 1)
        num, den = singleton_pgf(k, m, 2)
        proxy = num/den
        union = (t-empty)/t
        extra = k*sum((2*fibonacci(k+1)[k-s])**m for s in range(2, k))
        extra += 2 if k*m % 2 == 0 else 0
        adjacent = k*joint_base(k, (0, 1))**m
        yield dict(k=k, m=m, singleton_union=union,
                   ambiguity_upper=min(1, (t-empty+extra)/t),
                   singleton_proxy=proxy, adjacent_sum=adjacent/t,
                   map_lower=max(0, (num-(extra << k))/den),
                   map_upper=proxy,
                   map_upper_adjacent=min(1, (num+(adjacent << k))/den),
                   poisson_ambiguity=row["poisson_ambiguity"],
                   poisson_map=row["poisson_map"])


class RecordTests(unittest.TestCase):
    def test_sources(self):
        for n in range(2, 14):
            self.assertEqual(sorted(cyclic_words(n)),
                             [x for x in range(2**n) if admissible(x, n)])
        for i, l in enumerate([2, 1, 3, 4, 7, 11, 18, 29, 47]):
            self.assertEqual(lucas(i), l)

    def test_flip_masks_directly(self):
        for k, m in small_cases():
            n = k*m
            if n > 14:
                continue
            for x in cyclic_words(n):
                for s, found in enumerate(run_starts(x, k, m), start=1):
                    for r in range(k if s < k else 1):
                        mask = sum(1 << i for i in range(n) if (i-r) % k < s)
                        self.assertEqual((found >> r) & 1, admissible(x ^ mask, n))
                        self.assertEqual(record(x, n, k), record(x ^ mask, n, k))

    def test_exact_counts_and_bounds(self):
        for (k, m), (hist, singles, starts) in small().items():
            f, total = fibonacci(k+1), lucas(k*m)
            self.assertEqual(sum(r*c for r, c in hist.items()), total)
            self.assertEqual(sum(singles.values()), total)
            self.assertEqual(starts[:-1], [k*(2*f[k-s])**m for s in range(1, k)])
            self.assertEqual(starts[-1], 2 if k*m % 2 == 0 else 0)
            one = sum(r*c for r, c in singles.items())
            _, runs, pairs = list(finite_counts(k, m))[-1]
            self.assertEqual(runs, sum(starts))
            self.assertEqual(one, starts[0])
            self.assertEqual(pairs, sum(comb(r, 2)*c for r, c in singles.items()))
            amb = total-hist[1]
            self.assertLessEqual(one-pairs, amb)
            self.assertLessEqual(one*one, amb*(one+2*pairs))
            self.assertLessEqual(amb, runs)

    def test_singleton_pgf_and_map(self):
        for (k, m), (hist, singles, starts) in small().items():
            self.assertEqual(singleton_pgf(k, m, 1), (singles[0], lucas(k*m)))
            num, den = singleton_pgf(k, m, 2)
            self.assertEqual(num, sum(c << (k-r) for r, c in singles.items()))
            self.assertEqual(den, lucas(k*m) << k)
            actual = sum(hist.values()) << k
            self.assertGreaterEqual(actual, num-(sum(starts[1:]) << k))
            self.assertLessEqual(actual, num)  # entropy bound within each fiber
            adjacent = (1 if k == 2 else k)*joint_base(k, (0, 1))**m
            self.assertLessEqual(actual, num+(adjacent << k))

    def test_grid_and_thresholds(self):
        rows, cuts = grid()
        self.assertEqual(len(rows), 8*47)
        self.assertEqual(len(cuts), 8*3)
        for r in rows:
            self.assertTrue(0 <= r["ambiguity_lower"] <= r["ambiguity_upper"] <= 1)
        for c in cuts:
            self.assertLessEqual(c["upper"], float(c["target"]))
            self.assertLess(float(c["target"]), c["previous_lower"])

    def test_pgf_by_inclusion_exclusion(self):
        # Independent evaluation from all nonempty sets of marked residues.
        for k in range(2, 13):
            for m in (2, 7, 19):
                t = lucas(k*m)
                num = {1: t, 2: t << k}
                for mask in range(1, 1 << k):
                    selected = [i for i in range(k) if mask & (1 << i)]
                    count = joint_base(k, selected)**m
                    sign = (-1)**len(selected)
                    for b in num:
                        num[b] += sign*b**(k-len(selected))*count
                for b in num:
                    self.assertEqual(singleton_pgf(k, m, b), (num[b], t*b**k))


def render(rows):
    rows = list(rows)
    out = StringIO(newline="")
    writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: format(v, ".12g") if isinstance(v, float) else v
                         for k, v in row.items()})
    return out.getvalue().encode("utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write-csv", "--regenerate", action="store_true")
    mode.add_argument("--check", action="store_true")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()
    tests = unittest.defaultTestLoader.loadTestsFromTestCase(RecordTests)
    if not unittest.TextTestRunner(verbosity=2 if args.verbose else 1).run(tests).wasSuccessful():
        raise SystemExit(1)
    if args.write_csv or args.check:
        for name, rows in [("exact", exact()), ("histograms", histograms()),
                           ("bounds", grid()[0]), ("thresholds", grid()[1]),
                           ("singleton", singleton())]:
            path = Path(__file__).with_name(name + ".csv")
            data = render(rows)
            if args.write_csv:
                path.write_bytes(data)
            elif not path.is_file() or path.read_bytes() != data:
                raise SystemExit(f"{path.name} differs from recomputed data")
            print("wrote" if args.write_csv else "checked", path.name,
                  len(data.splitlines())-1, "rows")
