"""Certified routing on single-label pages. See ROUTING.md for proofs and limits.

Use --check to test synthetic cases and the saved trace against the main digit
study. Add --source /path/to/digits.csv.gz to rebuild every query from scratch.
"""
import argparse
from bisect import bisect_right
import csv
from itertools import accumulate, combinations
from pathlib import Path
import random
import unittest

from certify import Weights, bounds, winner
import digits as dig

ROOT = Path(__file__).resolve().parent
CAPS = (8, 16, 32)
RULES = ('global', 'pair', 'credit')
HEADER = ('query capacity tau any_pages prefix_pages prefix_keys credit_lb').split()
for name in RULES:
    HEADER.extend(name+'_'+k for k in ('pages', 'keys', 'forced_disagrees'))
TABLE = ('capacity tau rule queries all_pages metadata_bytes mean_pages mean_keys '
         'p95_keys mean_cold_bytes cold_saved_pct cold_larger_than_full '
         'fewer_keys same_keys more_keys mean_keys_saved certified_by_cap '
         'forced_disagrees mean_any_pages mean_prefix_pages mean_prefix_keys '
         'mean_credit_lb mean_excess_keys').split()


class Plan:
    """Public columns are (label, lower, upper, cost). Outcomes are separate."""
    def __init__(self, public, classes):
        self.data = public
        self.l = [0] * classes
        self.h = [0] * classes
        self.order = sorted(range(len(public)), key=lambda j: public[j][1]-public[j][2])
        self.ranks = [None] * len(public)
        self.queues = [[] for _ in range(classes)]
        for rank, j in enumerate(self.order):
            c, low, high, cost = public[j]
            assert 0 <= low <= high and cost > 0
            self.ranks[j] = rank
            self.queues[c].append(j)
            self.l[c] += low
            self.h[c] += high

    def run(self, mode, fetch):
        """Only fetch(j) reveals page j. No access to the offline oracle."""
        low, high = self.l[:], self.h[:]
        classes = range(len(low))
        partial = [0] * len(low)
        cap = len(self.order) // 4
        fallback = None
        position = [0] * len(low)
        residual = [row[3] for row in self.data]
        paid = 0
        chosen = []
        for r in range(len(self.order) + 1):
            a = max(classes, key=low.__getitem__)
            b = max((c for c in classes if c != a), key=high.__getitem__)
            if low[a] > high[b]:
                return a, chosen, paid, int(fallback is not None and fallback != a)
            if r == len(self.order):
                raise ArithmeticError('Strict decision unavailable even after full read')
            if r == cap:
                fallback = max(classes, key=partial.__getitem__)
            if mode == 'global':
                j = self.order[r]
            else:
                heads = [self.queues[c][position[c]] for c in (a, b)
                         if position[c] < len(self.queues[c])]
                if not heads:
                    raise ArithmeticError('Unresolved pair with no remaining pages')
                if mode == 'pair':
                    j = min(heads, key=self.ranks.__getitem__)
                elif mode == 'credit':
                    j = min(heads, key=lambda p: (residual[p], self.ranks[p]))
                    step = residual[j]
                    paid += step
                    for p in heads:
                        residual[p] -= step
                else:
                    raise ValueError(mode)
            c, old_l, old_h, _ = self.data[j]
            assert j == self.queues[c][position[c]]
            position[c] += 1
            chosen.append(j)
            new_l, new_h = fetch(j)
            assert old_l <= new_l <= new_h <= old_h
            low[c] += new_l - old_l
            high[c] += new_h - old_h
            partial[c] += new_l
        raise AssertionError('Unreachable')

    def oracle(self, opened, target, ordered):
        """Minimum certificate costs given all outcomes. For unrestricted sets
        only the page count is computed. Prefix costs use record counts too.
        """
        progress, costs = [], []
        for c, queue in enumerate(self.queues):
            gain = [(opened[j][0]-self.data[j][1] if c == target
                     else self.data[j][2]-opened[j][1]) for j in queue]
            if not ordered:
                gain.sort(reverse=True)
            progress.append(list(accumulate(gain, initial=0)))
            costs.append(list(accumulate((self.data[j][3] for j in queue), initial=0)))
        best_pages, best_keys = len(self.order)+1, sum(x[3] for x in self.data)+1
        for j, delta in enumerate(progress[target]):
            threshold = self.l[target] + delta
            pages, keys = j, costs[target][j]
            for c, gains in enumerate(progress):
                if c == target:
                    continue
                needed = bisect_right(gains, self.h[c]-threshold)
                if needed == len(gains):
                    break
                pages += needed
                if ordered:
                    keys += costs[c][needed]
            else:
                best_pages = min(best_pages, pages)
                best_keys = min(best_keys, keys)
        assert best_pages <= len(self.order)
        return best_pages, (best_keys if ordered else None)


def inspect(plan, opened, target):
    arbitrary, _ = plan.oracle(opened, target, False)
    ordered, cost = plan.oracle(opened, target, True)
    tail = []
    for mode in RULES:
        label, pages, paid, e = plan.run(mode, opened.__getitem__)
        assert label == target
        keys = sum(plan.data[p][3] for p in pages)
        assert arbitrary <= ordered <= len(pages) and cost <= keys
        if mode == 'global':
            baseline = set(pages)
        elif mode == 'pair':
            assert set(pages) <= baseline
        else:
            assert keys <= 2*paid and paid <= cost
        tail.extend([len(pages), keys, e])
    return [arbitrary, ordered, cost, paid] + tail


def rebuild(path):
    x, y = dig.source(path)
    weights = {t: Weights(t, 16384) for t in dig.TAUS}
    plans = {b: [dig.summarize_page(ids, x, y) for ids in dig.group('label', b, x, y)]
             for b in CAPS}
    rows = []
    for a, q in enumerate(x[dig.N:]):
        ds = [dig.distance(q, u) for u in x[:dig.N]]
        norm = sum(t*t for t in q)
        reference = {t: winner(*dig.exact(range(dig.N), y, ds, w))
                     for t, w in weights.items()}
        assert all(c is not None for c in reference.values())
        for b, spec in plans.items():
            pages = [dig.describe(q, norm, s) for s in spec]
            for t, w in weights.items():
                public, opened = [], []
                for ids, hist, lo, hi, total in pages:
                    c = hist.index(len(ids))
                    l, h = bounds(w, hist, lo, hi, total)
                    el, eh = dig.exact(ids, y, ds, w)
                    assert l[c] <= el[c] <= eh[c] <= h[c]
                    public.append((c, l[c], h[c], len(ids)))
                    opened.append((el[c], eh[c]))
                rows.append([a, b, t] + inspect(Plan(public, dig.NC), opened, reference[t]))
        if (a+1) % 50 == 0:
            print('Rebuilt', a+1, 'queries', flush=True)
    return rows


def summarize(rows):
    assert dig.BOX+dig.EXTRA == 270 and dig.RECORD == 65
    label = {tuple(r[:3]): tuple(r[-3:]) for r in dig.read_log(ROOT/'digits-label.csv')}
    assert [tuple(r[:3]) for r in rows] == [
        (q,b,t) for q in range(dig.Q) for b in CAPS for t in dig.TAUS]
    out = []
    for b in CAPS:
        sizes = sorted(dig.page_sizes('label', b))
        p = len(sizes)
        metadata = 270*p
        cumulative = list(accumulate(sizes, initial=0))
        def check_budget(pages, keys):
            assert 0 <= pages <= p
            assert cumulative[pages] <= keys <= dig.N - cumulative[p-pages]
        for t in dig.TAUS:
            group = [r for r in rows if r[1:3] == [b, t]]
            n = len(group)
            assert n == dig.Q
            for row in group:
                assert len(row) == len(HEADER)
                assert tuple(row[7:10]) == label[tuple(row[:3])]
                assert 0 <= row[3] <= row[4] <= min(row[7],row[10],row[13])
                assert cumulative[row[4]] <= row[5] <= min(row[8],row[11],row[14])
                assert row[10] <= row[7] and row[11] <= row[8]
                assert row[14] <= 2*row[6] <= 2*row[5]
            mean = lambda col: dig.fmt(sum(r[col] for r in group)/n)
            for i, mode in enumerate(RULES):
                s = 7+3*i
                for row in group:
                    pages, keys, err = row[s:s+3]
                    check_budget(pages, keys)
                    assert err in (0, 1) and (not err or pages > p//4)
                keys = sorted(r[s+1] for r in group)
                saved = [r[8]-r[s+1] for r in group]
                cold = [metadata+65*k for k in keys]
                total = 65*dig.N
                out.append([b, t, mode, n, p, metadata, mean(s), mean(s+1),
                            keys[(95*n+99)//100-1], dig.fmt(sum(cold)/n),
                            dig.fmt(100*(1-sum(cold)/(n*total))), sum(z>total for z in cold),
                            sum(z>0 for z in saved), saved.count(0), sum(z<0 for z in saved),
                            dig.fmt(sum(saved)/n), sum(r[s]<=p//4 for r in group),
                            sum(r[s+2] for r in group), mean(3), mean(4), mean(5), mean(6),
                            dig.fmt(sum(r[s+1]-r[5] for r in group)/n)])
    return out


def load_rows(path):
    with path.open(encoding='ascii', newline='') as f:
        reader = csv.reader(f)
        assert next(reader) == HEADER
        return [list(map(int, row)) for row in reader]


class Checks(unittest.TestCase):
    def test_greedy_arbitrary_loss_against_prefix(self):
        for m in (1, 2, 5, 23, 100):
            public = [(0, 4*m-1, 4*m+1, 1)] + [(1, 0, 4, 1)]*m
            opened = [(4*m+1, 4*m+1)] + [(4, 4)]*m
            plan = Plan(public, 2)
            self.assertEqual(plan.oracle(opened, 0, True), (1, 1))
            self.assertEqual(plan.run('pair', opened.__getitem__)[1],
                             list(range(1, m+1))+[0])
            label, used, budget, _ = plan.run('credit', opened.__getitem__)
            self.assertEqual((label, used, budget), (0, [1, 0], 1))

    def test_first_deviation_witnesses(self):
        # On an all-upper history, reading anything but the next global B
        # page has an alternative completion on which global stops first.
        for m in range(1, 9):
            public = [(0, 4*m-1, 4*m+1, 1)] + [(1, 0, 4, 1)]*m
            plan = Plan(public, 2)
            for j in range(1, m+1):
                opened = [(4*m-1, 4*m-1)] + [(4, 4)]*m
                opened[j] = (0, 0)
                self.assertEqual(plan.run('global', opened.__getitem__)[1],
                                 list(range(1, j+1)))
                for deviation in [0]+list(range(j+1, m+1)):
                    low, high = plan.l[:], plan.h[:]
                    for p in list(range(1, j))+[deviation]:
                        c, lo, hi, cost = public[p]
                        low[c] += opened[p][0]-lo
                        high[c] += opened[p][1]-hi
                    self.assertIsNone(winner(low, high))

    def test_credit_can_cost_more(self):
        data = [(0, 4, 6, 1), (1, 0, 4, 1), (1, 0, 4, 1)]
        get = [(5,5), (1,1), (1,1)].__getitem__
        plan = Plan(data, 2)
        self.assertEqual(plan.run('pair', get)[1], [1, 2])
        self.assertEqual(plan.run('credit', get)[1], [1, 0, 2])

    def test_forced_error_despite_saved_keys(self):
        data = [(0, 0, 4, 1), (1, 2, 9, 1), (2, 3, 7, 1), (0, 0, 5, 1)]
        get = [(2, 2), (7, 7), (5, 5), (2, 2)].__getitem__
        plan = Plan(data, 3)
        self.assertEqual(plan.run('global', get), (1, [1, 3, 0, 2], 0, 0))
        self.assertEqual(plan.run('pair', get), (1, [3, 1, 2], 0, 1))

    def test_unresolvable_tie(self):
        plan = Plan([(0,0,2,1), (1,0,2,1)], 2)
        for mode in RULES:
            with self.assertRaises(ArithmeticError):
                plan.run(mode, lambda p: (1,1))

    def test_zero_reads(self):
        plan = Plan([(0,4,6,2), (1,0,3,1)], 2)
        def forbidden(_):
            raise AssertionError('Unnecessary fetch')
        for mode in RULES:
            self.assertEqual(plan.run(mode, forbidden), (0, [], 0, 0))

    def test_against_all_subsets(self):
        rng = random.Random(28125)
        checks = 0
        for _ in range(250):
            n = rng.randint(2, 8)
            k = rng.randint(2, min(4,n))
            public, opened = [], []
            for i in range(n):
                a,b,c,d = sorted(rng.choices(range(11), k=4))
                public.append((i%k, a, d, rng.randint(1, 6)))
                opened.append((b,c))
            plan = Plan(public,k)
            def decision(ids):
                low, high = plan.l[:], plan.h[:]
                for j in ids:
                    tag, l, h, cost = public[j]
                    low[tag] += opened[j][0]-l
                    high[tag] += opened[j][1]-h
                return winner(low, high)
            target = decision(range(n))
            if target is None:
                continue
            checks += 1
            brute, prefix, price = n+1, n+1, 6*n+1
            for count in range(n+1):
                for ids in combinations(range(n), count):
                    if decision(ids) != target:
                        continue
                    brute = min(brute,count)
                    if all(not any(i in ids and j not in ids
                                   for j,i in zip(q,q[1:])) for q in plan.queues):
                        prefix = min(prefix,count)
                        price = min(price,sum(public[j][3] for j in ids))
            result = inspect(plan, opened, target)
            self.assertEqual(result[:3], [brute, prefix, price])
            self.assertLessEqual(result[-2], 2*price)
        self.assertGreater(checks, 60)

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source', type=Path)
    ap.add_argument('--check', action='store_true')
    ap.add_argument('-v', action='store_true')
    args = ap.parse_args()
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(Checks)
    if not unittest.TextTestRunner(verbosity=2 if args.v else 1).run(suite).wasSuccessful():
        raise SystemExit(1)
    path = ROOT/'routing-trace.csv'
    rows = rebuild(args.source) if args.source else load_rows(path)
    summary = summarize(rows)
    if args.source:
        dig.transfer(path, HEADER, rows, args.check)
    dig.transfer(ROOT/'routing.csv', TABLE, summary, args.check)
    print('Checked' if args.check else 'Generated', len(summary), 'summaries from', len(rows), 'query settings')
