"""Integer page-read study on a held-out split of the scikit-learn digits copy.

See DIGITS.md for the pinned input, summary definitions and caveats.
The default --check uses three derived query logs. Pass --source to rebuild them.
"""
import argparse
import csv
import gzip
import hashlib
import io
from math import ceil
from pathlib import Path
from statistics import median
import unittest

from certify import Weights, bounds, winner

ROOT = Path(__file__).resolve().parent
DATA_SHA = '6ebb3d2fee246a4e99363262ddf8a00a3c41bee6014c373ed9d9216ba7f651b8'
N, Q, DIM, NC = 1500, 297, 64, 10
TAUS = (64, 256, 1024, 4096)
CAPACITIES = (4, 8, 16, 32, 64)
LAYOUTS = ('source', 'spatial', 'label')
RULES = ('box', 'fixed', 'sum')
CLASSES = range(NC)
LABEL_COUNTS = (151, 151, 150, 153, 148, 152, 151, 149, 146, 149)
RECORD = DIM + 1  # a byte per coordinate, plus one for the label
BOX = 2 * DIM + NC
EXTRA = DIM * 2 + 4
TRACE = ['query', 'capacity', 'tau', 'correct']
for _r in RULES:
    TRACE.extend(_r + '_' + f for f in ('pages', 'keys', 'forced_disagrees'))


def source(path):
    b = path.read_bytes()
    if b.startswith(b'\x1f\x8b'):
        b = gzip.decompress(b)
    if hashlib.sha256(b).hexdigest() != DATA_SHA:
        raise ValueError('Use the exact pinned digits.csv.gz or its decompressed bytes')
    rows = [tuple(map(int, row)) for row in csv.reader(io.StringIO(b.decode('ascii')))]
    assert len(rows) == N + Q and all(len(row) == DIM + 1 for row in rows)
    x, label = [r[:-1] for r in rows], [r[-1] for r in rows]
    assert all(0 <= a <= 16 for row in x for a in row)
    assert set(label) == set(CLASSES)
    assert tuple(label[:N].count(i) for i in CLASSES) == LABEL_COUNTS
    return x, label


def sizes(n, k):
    """Balanced leaf sizes. The left subtree gets floor(k/2) leaves."""
    if k == 1:
        yield n
        return
    left = k // 2
    j = (n * left) // k
    yield from sizes(j, left)
    yield from sizes(n - j, k - left)


def page_sizes(layout, b):
    if layout == 'source':
        return [min(b, N - j) for j in range(0, N, b)]
    groups = LABEL_COUNTS if layout == 'label' else (N,)
    return [size for n in groups for size in sizes(n, ceil(n / b))]


def split(ids, k, x):
    if k == 1:
        yield ids
        return
    n = len(ids)
    variances = [n * sum(t*t for t in col) - sum(col)**2
                 for col in zip(*(x[i] for i in ids))]
    dim = variances.index(max(variances))
    ids = sorted(ids, key=lambda i: (x[i][dim], i))
    left = k // 2
    j = n * left // k
    yield from split(ids[:j], left, x)
    yield from split(ids[j:], k-left, x)


def group(layout, b, x, y):
    if layout == 'source':
        for j in range(0, N, b):
            yield list(range(j, min(j+b, N)))
    elif layout == 'spatial':
        yield from split(list(range(N)), ceil(N/b), x)
    else:
        for c in CLASSES:
            ids = [i for i in range(N) if y[i] == c]
            yield from split(ids, ceil(len(ids)/b), x)


def summarize_page(ids, x, y):
    labels = [y[i] for i in ids]
    counts = [labels.count(j) for j in CLASSES]
    cols = list(zip(*(x[i] for i in ids)))
    box = tuple((min(c), max(c), sum(c)) for c in cols)
    norm_total = sum(t*t for i in ids for t in x[i])
    assert max(counts) < 256 and max(t[2] for t in box) < 65536 and norm_total < 2**32
    return ids, counts, box, norm_total


def describe(q, qnorm, page):
    ids, counts, box, norm_total = page
    lo = hi = dot = 0
    for a, (l, h, s) in zip(q, box):
        dl, dh = a - l, a - h
        lo += dl*dl if dl < 0 else (dh*dh if dh > 0 else 0)
        hi += max(dl*dl, dh*dh)
        dot += a*s
    return ids, counts, lo, hi, len(ids)*qnorm + norm_total - 2*dot


def exact(ids, y, ds, w):
    l, h = [0]*NC, [0]*NC
    for i in ids:
        c, d = y[i], ds[i]
        l[c] += w.lo[d]
        h[c] += w.hi[d]
    return l, h


def width(pair):
    return max(h - l for l, h in zip(*pair))


def resolve(initial, opened, order, counts, full):
    """The offline experiment looks up opened contributions only when fetched."""
    l, h = [list(map(sum, zip(*col))) for col in zip(*initial)]
    read = 0
    cap = len(order) // 4
    error = 0
    partial = [0]*NC
    for r in range(len(order)+1):
        chosen = winner(l, h)
        if chosen is not None:
            assert chosen == full
            return r, read, error
        if r == cap:
            # Compare an explicit fallback when forced to answer at the deadline.
            error = int(partial.index(max(partial)) != full)
        if r == len(order):
            raise AssertionError('Even a full scan could not certify the reference')
        j = order[r]
        read += counts[j]
        low, high = initial[j]
        el, eh = opened[j]
        for i in CLASSES:
            l[i] += el[i] - low[i]
            h[i] += eh[i] - high[i]
            if r < cap:
                partial[i] += el[i]


def trace(pages, ds, y, w, full):
    boxes, sums, opened, counts = [], [], [], []
    for ids, hist, lo, hi, total in pages:
        a = bounds(w, hist, lo, hi, None)
        b = bounds(w, hist, lo, hi, total)
        e = exact(ids, y, ds, w)
        assert all(al <= bl <= el <= eh <= bh <= ah
                   for al, bl, el, eh, bh, ah in zip(a[0], b[0], e[0], e[1], b[1], a[1]))
        boxes.append(a)
        sums.append(b)
        opened.append(e)
        counts.append(len(ids))
    # Python's sort preserves ascending page index on exact ties.
    order = sorted(range(len(pages)), key=lambda i: -width(boxes[i]))
    adapted = sorted(range(len(pages)), key=lambda i: -width(sums[i]))
    old = resolve(boxes, opened, order, counts, full)
    fixed = resolve(sums, opened, order, counts, full)
    updated = resolve(sums, opened, adapted, counts, full)
    assert fixed[0] <= old[0] and fixed[1] <= old[1]
    return old + fixed + updated


def distance(q, x):
    return sum((u-v)**2 for u, v in zip(q, x))


def rebuild(path):
    x, y = source(path)
    weights = {t: Weights(t, 16384) for t in TAUS}
    plans = {}
    for layout in LAYOUTS:
        for b in CAPACITIES:
            groups = list(group(layout, b, x, y))
            assert sorted(i for ids in groups for i in ids) == list(range(N))
            assert [len(ids) for ids in groups] == page_sizes(layout, b)
            plans[layout, b] = [summarize_page(ids, x, y) for ids in groups]
    out = {layout: [] for layout in LAYOUTS}
    for a, q in enumerate(x[N:]):
        if a % 25 == 0:
            print('Query', a+1, 'of', Q, flush=True)
        ds = [distance(q, row) for row in x[:N]]
        qnorm = sum(t*t for t in q)
        reference = {}
        for t, w in weights.items():
            reference[t] = winner(*exact(range(N), y, ds, w))
            if reference[t] is None:
                raise AssertionError(('unresolved reference winner', t, a))
        for (layout, b), plan in plans.items():
            pages = [describe(q, qnorm, p) for p in plan]
            assert all(total == sum(ds[i] for i in ids)
                       and all(lo <= ds[i] <= hi for i in ids)
                       for ids, _, lo, hi, total in pages)
            for t, w in weights.items():
                full = reference[t]
                row = [a, b, t, int(full == y[N+a])]
                row.extend(trace(pages, ds, y, w, full))
                out[layout].append(row)
    return out


SUMMARY = ('layout capacity tau rule all_pages queries correct metadata_bytes '
           'key_total page_total mean_pages mean_keys p50_keys p95_keys max_keys '
           'full_reads no_reads payload_saved_pct mean_cold_bytes cold_saved_pct '
           'cold_larger_than_full fewer_pages_vs_box more_pages_vs_box '
           'mean_key_reduction_vs_box quarter_cap certified_by_cap forced_disagrees').split()


def fmt(x):
    return format(x, '.6f')


def summarize(logs):
    rows = []
    reference_correct = {}
    for layout in LAYOUTS:
        data = logs[layout]
        keys = [(a, b, t) for a in range(Q) for b in CAPACITIES for t in TAUS]
        assert [tuple(r[:3]) for r in data] == keys
        grouped = {(b, t): [] for b in CAPACITIES for t in TAUS}
        for r in data:
            assert len(r) == len(TRACE)
            q, b, t, correct = r[:4]
            assert correct in (0, 1) and correct == reference_correct.setdefault((q, t), correct)
            assert r[7] <= r[4] and r[8] <= r[5] and r[9] <= r[6]
            grouped[b, t].append(r)
        for (b, t), group_rows in grouped.items():
            sizes_sorted = sorted(page_sizes(layout, b))
            p = len(sizes_sorted)
            cap = p // 4
            cumulative = [0]
            for s in sizes_sorted:
                cumulative.append(cumulative[-1] + s)
            assert cumulative[-1] == N
            correct = sum(r[3] for r in group_rows)
            for j, rule in enumerate(RULES):
                start = 4 + 3*j
                pages, read, errors = zip(*(r[start:start+3] for r in group_rows))
                for opened, k, e in zip(pages, read, errors):
                    assert 0 <= opened <= p
                    assert cumulative[opened] <= k <= N - cumulative[p-opened]
                    assert e in (0, 1) and (opened > cap or not e)
                meta = (BOX + (0 if j == 0 else EXTRA)) * p
                traffic = sum(read) * RECORD + meta * Q
                base = N * Q * RECORD
                rows.append([
                    layout, b, t, rule, p, Q, correct, meta, sum(read), sum(pages),
                    fmt(sum(pages)/Q), fmt(sum(read)/Q), median(read),
                    sorted(read)[ceil(.95*Q)-1], max(read),
                    read.count(N), read.count(0), fmt(100*(N*Q - sum(read))/(N*Q)),
                    fmt(traffic/Q), fmt(100*(base-traffic)/base),
                    sum(meta + x*RECORD > N*RECORD for x in read),
                    sum(x < row[4] for x, row in zip(pages, group_rows)),
                    sum(x > row[4] for x, row in zip(pages, group_rows)),
                    fmt(sum(row[5]-k for k, row in zip(read, group_rows))/Q),
                    cap, sum(x <= cap for x in pages), sum(errors)])
    assert len(rows) == len(LAYOUTS)*len(CAPACITIES)*len(TAUS)*len(RULES)
    return rows


def read_log(path):
    with path.open(encoding='ascii', newline='') as f:
        reader = csv.reader(f)
        assert next(reader) == TRACE
        return [list(map(int, row)) for row in reader]


def transfer(path, header, rows, check):
    s = io.StringIO()
    w = csv.writer(s, lineterminator='\n')
    w.writerow(header)
    w.writerows(rows)
    body = s.getvalue().encode('ascii')
    if check:
        assert path.read_bytes() == body, 'Table does not match: ' + path.name
    else:
        path.write_bytes(body)


class Checks(unittest.TestCase):
    def test_balanced_layouts(self):
        for n in range(1, 101):
            for k in range(1, n+1):
                dims = list(sizes(n, k))
                self.assertEqual(len(dims), k)
                self.assertEqual(sum(dims), n)
                self.assertLessEqual(max(dims)-min(dims), 1)
        for layout in LAYOUTS:
            for b in CAPACITIES:
                dims = page_sizes(layout, b)
                self.assertEqual(sum(dims), N)
                self.assertTrue(min(dims) >= 1 and max(dims) <= b)

    def test_layout_ties(self):
        x = [(i % 3, i % 3) for i in range(12)]
        leaves = list(split(list(range(12)), 3, x))
        self.assertEqual(leaves, [[0, 3, 6, 9], [1, 4, 7, 10], [2, 5, 8, 11]])

    def test_summaries(self):
        x = [(0, 3, 4), (4, 1, 8), (3, 5, 2)]
        page = summarize_page([0, 1, 2], x, [1, 2, 1])
        for q in ((0, 0, 0), (2, 1, 8), (2, 2, 3), (16, 16, 16)):
            _, hist, lo, hi, total = describe(q, sum(a*a for a in q), page)
            d = [distance(q, a) for a in x]
            self.assertEqual(total, sum(d))
            self.assertEqual(hist[1:3], [2, 1])
            self.assertTrue(all(lo <= b <= hi for b in d))

    def test_quarter_budget(self):
        def pair(a, b):
            return [a, b] + [0]*8
        loose = [(pair(0, 0), pair(9, 9))] * 4
        opened = [(x, x) for x in (pair(3, 1), pair(0, 6), pair(0, 5), pair(0, 4))]
        # First read alone favors class zero. The full decision favors class one.
        self.assertEqual(resolve(loose, opened, list(range(4)), [2]*4, 1), (4, 8, 1))
        self.assertEqual(resolve(opened, opened, list(range(4)), [2]*4, 1), (0, 0, 0))

    def test_small_end_to_end(self):
        w = Weights(32, 500)
        x = [(3, 1), (4, 2), (9, 10), (8, 10), (14, 14), (13, 14)]
        y = [2, 2, 0, 3, 1, 6]
        q = (3, 2)
        ds = [distance(q, z) for z in x]
        pages = [describe(q, 13, summarize_page([i, i+1], x, y)) for i in (0, 2, 4)]
        full = winner(*exact(range(6), y, ds, w))
        self.assertEqual(full, 2)
        result = trace(pages, ds, y, w, full)
        self.assertEqual(result[0], 0)
        self.assertEqual(result[3], 0)
        self.assertEqual(result[6], 0)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, help='Pinned gzip or exact decompressed CSV')
    parser.add_argument('--check', action='store_true', help='Compare without writing')
    parser.add_argument('-v', action='store_true')
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(Checks)
    if not unittest.TextTestRunner(verbosity=2 if args.v else 1).run(suite).wasSuccessful():
        raise SystemExit(1)
    paths = {l: ROOT / ('digits-' + l + '.csv') for l in LAYOUTS}
    logs = (rebuild(args.source) if args.source else
            {l: read_log(p) for l, p in paths.items()})
    summary = summarize(logs)
    if args.source:
        for l, p in paths.items():
            transfer(p, TRACE, logs[l], args.check)
    transfer(ROOT / 'digits-summary.csv', SUMMARY, summary, args.check)
    print('Checked' if args.check else 'Generated', len(summary), 'summaries from',
          sum(len(log) for log in logs.values()), 'query settings.')

