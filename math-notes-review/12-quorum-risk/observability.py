"""Independent integer checks of the observability results. Python 3.10+, offline.

The new analysis imports no project modules. --upstream checks original files
from a local NetLatency-Data/Seattle directory, including their exact bytes.
"""
from argparse import ArgumentParser
from collections import Counter
import csv
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from io import StringIO
from itertools import combinations, product
from math import comb, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FRAMES = range(22, 689, 43)
BUDGETS = (200, 300, 400, 500)
SIZES = (3, 5, 7)
A = (3, 1, 1)
B = (1, 3, 1)


def rows(caps, k):
    return [r for r in product(*(range(n+1) for n in caps)) if sum(r) == k]


@lru_cache(None)
def hits(n, k, x):
    """Count panels of k with j slow members in a pool of n containing x slow."""
    return tuple(comb(x, j) * comb(n-x, k-j) for j in range(k+1))


def numerator(caps, r, x, threshold):
    """Integer polynomial convolution, one factor per pool."""
    p = [1]
    for n, k, y in zip(caps, r, x, strict=True):
        tmp = [0] * (len(p) + k)
        for i, v in enumerate(p):
            for j, w in enumerate(hits(n, k, y)):
                tmp[i+j] += v*w
        p = tmp
    return sum(p[threshold:])


def weight(caps, r):
    return prod(comb(n, k) for n, k in zip(caps, r, strict=True))


def query(r, x):
    caps = (8, 8, 8)
    return Q(numerator(caps, r, x, sum(r)//2 + 1), weight(caps, r))


class Basis:
    """Sparse elimination mod a prime. A successful pivot certifies real rank >= rank mod p."""
    def __init__(self):
        self.rows = {}

    def add(self, v):
        p = 1000003
        v = {i: t % p for i, t in enumerate(v) if t % p}
        while v:
            i = min(v)
            if i not in self.rows:
                inv = pow(v[i], -1, p)
                self.rows[i] = {j: t * inv % p for j, t in v.items()}
                return
            factor = v[i]
            for j, t in self.rows[i].items():
                y = (v.get(j, 0)-factor*t) % p
                if y:
                    v[j] = y
                else:
                    v.pop(j, None)

    def __len__(self):
        return len(self.rows)


def check_rank(caps, workload):
    """Build the full observed matrix directly from indicator cells and panel counts."""
    b = Basis()
    d, n = len(caps), sum(caps)
    grid = list(product(*(range(c+1) for c in caps)))
    for i in range(d):
        key = [x[:i]+x[i+1:] for x in grid]
        for a in sorted(set(key)):
            b.add(int(q == a) for q in key)
    ranks = [len(b)]
    assert len(b) == len(grid)-prod(caps)
    for j in range(n+1):
        b.add(int(sum(x) == j) for x in grid)
    ranks.append(len(b))
    assert len(b) == ranks[0]+n-d+1
    for k, h in workload:
        layouts = rows(caps, k)
        pivot = max((r for r in layouts if min(r)), key=lambda r: weight(caps, r))
        n0 = len(b)
        pooled = [0]*len(grid)
        for r in sorted(layouts, key=lambda r: r == pivot):
            v = [numerator(caps, r, x, h) for x in grid]
            pooled = [a+c for a, c in zip(pooled, v)]
            before = len(b)
            b.add(v)
            assert len(b)-before == int(min(r) > 0 and r != pivot)
        assert pooled == [sum(hits(n, k, sum(x))[h:]) for x in grid]
        assert len(b)-n0 == sum(min(r) > 0 for r in layouts)-1
        ranks.append(len(b))
    print("Dimensions", caps, workload, ranks)
    return ranks


def check_witnesses():
    p = ((2, 0, 0), (0, 2, 8), (0, 8, 0), (8, 0, 8), (8, 2, 0), (2, 8, 8))
    q = tuple((y, x, z) for x, y, z in p)

    def margins(data):
        return [Counter((x[i], x[j]) for x in data) for i, j in combinations(range(3), 2)]

    def mean(r, data):
        return sum(query(r, x) for x in data) / len(data)
    assert margins(p) == margins(q)
    assert Counter(map(sum, p)) == Counter(map(sum, q))
    assert mean(A, p) == mean(B, q) == Q(37, 84)
    assert mean(B, p) == mean(A, q) == Q(31, 84)

    even, odd = [[x for x in product((0, 8), repeat=3) if sum(x)//8 % 2 == bit]
                 for bit in (0, 1)]
    assert margins(even) == margins(odd)
    gap = mean((1, 1, 1), even) - mean((1, 1, 1), odd)
    w = Q(8**3, comb(24, 3))
    assert gap == Q(1, 2) and w == Q(64, 253)
    for a in (even, odd):
        pooled = sum(Q(sum(hits(24, 3, sum(x))[2:]), comb(24, 3)) for x in a)/4
        assert pooled == Q(1, 2) + w*(mean((1, 1, 1), a) - Q(1, 2))
    for x in product(range(9), repeat=3):
        u, v, z = (Q(j, 8)-Q(1, 2) for j in x)
        assert query((1, 1, 1), x) == (1+u+v+z)/2 - 2*u*v*z


def check_original():
    """Recompute original pair endpoints via Lagrange weights and inclusion counts."""
    m, m2 = Q(24, 100), Q(24, 100)+2*Q(276, 10000)
    # A panel count is free to put zero mass on any support point.
    scores = []
    for s in combinations(range(25), 3):
        def mass(i):
            j, k = [x for x in s if x != i]
            return (m2-(j+k)*m+j*k)/((i-j)*(i-k))
        w = list(map(mass, s))
        if min(w) < 0:
            continue
        assert sum(w) == 1 and sum(y*x for x, y in zip(s, w)) == m
        u = [sum(y*Q(sum(hits(24, k, x)[k//2+1:]), comb(24, k))
                 for x, y in zip(s, w)) for k in SIZES]
        scores.append(u+[u[-1]-u[0]])
    with (ROOT/'independence.csv').open() as f:
        table = list(csv.DictReader(f))
    assert [int(t['r']) for t in table] == list(SIZES)
    for a, b in enumerate(table):
        z = [v[a] for v in scores]
        assert (min(z), max(z)) == (Q(b['lower']), Q(b['upper']))
    v = [a[3] for a in scores]
    assert (min(v), max(v)) == (-Q(3, 10000), Q(11, 415625))
    print("Pair constraints:", comb(25, 3), "supports,", len(v), "feasible")


def fits(f, start, end, degree, tolerance, strict):
    """Eliminate intercept and slope in |f(x)-b-l*x-c*x^2| <= tolerance*x.

    For strict comparison the equality at zero is still hard. Every other
    inequality is strict, so every two-node condition is then strict.
    """
    if end-start <= degree:
        return True

    def bad(l, u):
        return l >= u if strict else l > u

    # After eliminating b, each interval is a condition on l+c*(i+j).
    lower, upper = {}, {}
    for i, j in combinations(range(start, end+1), 2):
        s = i+j if degree == 2 else 0
        lo = (f[j]-f[i]-tolerance*(i+j))/(j-i)
        hi = (f[j]-f[i]+tolerance*(i+j))/(j-i)
        lower[s] = max(lower.get(s, lo), lo)
        upper[s] = min(upper.get(s, hi), hi)
        if bad(lower[s], upper[s]):
            return False
    # Eliminate l to bound c on the real line. For degree one the
    # previous test for the single key zero has already finished.
    low = high = None
    for s, t in combinations(sorted(lower), 2):
        a, b = (lower[t]-upper[s])/(t-s), (upper[t]-lower[s])/(t-s)
        low = a if low is None else max(low, a)
        high = b if high is None else min(high, b)
        if bad(low, high):
            return False
    return True


def cost_for_tolerance(slope, strict=False):
    """Shortest prefix path given error, reversing the original optimization."""
    work = [[Q(sum(hits(24, k, x)[k//2+1:]), comb(24, k)) for x in range(25)]
            for k in SIZES]
    cost = list(range(26))
    for start in range(25):
        cost[start+1] = min(cost[start+1], cost[start]+1)
        for d in (1, 2):
            for end in range(start+d, 25):
                if not all(fits(f, start, end, d, slope/2, strict) for f in work):
                    break  # Any containing interval also fails.
                cost[end+1] = min(cost[end+1], cost[start]+d+1)
    return cost[-1]


def check_extension():
    """Confirm witness masses and losses by inversion of factorial moments."""
    p = Q(1, 100)
    # Expand the independent seven-panel loss at p without differentiation.
    coef = [0, 0, 0, 0, 35, -84, 70, -20]
    expansion = [sum(a*comb(i, j)*p**(i-j) for i, a in enumerate(coef) if i >= j)
                 for j in range(8)]
    limit = p*(1-p)*sum(expansion[j]*Q(53, 100)**(j-2) for j in range(3, 8))
    assert limit == Q('0.0204838692894')

    @lru_cache(None)
    def seven(n, x):
        return sum((-1)**(j-4)*comb(j-1, 3)*comb(7, j)*Q(comb(x, j), comb(n, j))
                   for j in range(4, 8))

    with (ROOT/'extension.csv').open() as f:
        data = list(csv.DictReader(f))
    assert [int(row['N']) for row in data] == [*range(7, 101), *(10**k for k in range(2, 7))]
    for row in data:
        n = int(row['N'])
        q = {int(s): Q(v) for s, v in (item.split(':') for item in row['nodes_and_mass'].split('|'))}
        assert all(0 <= i <= n and m >= 0 for i, m in q.items())
        for j in range(3):
            assert sum(m*comb(i, j) for i, m in q.items()) == comb(n, j)*p**j
        val = sum(m*seven(n, i) for i, m in q.items())
        assert val == Q(row['loss']) and n*(val-expansion[0]) == Q(row['N_times_excess'])
        if row['type'] == 'exact_upper':
            assert all(seven(n, x)*comb(n, 2)*p**2 <= val*comb(x, 2) for x in range(n+1))
        else:
            assert Q(row['limit_for_witness']) == limit


def panel_strings(values):
    for t in BUDGETS:
        yield ''.join(str(sum(y > t for y in values[k:k+8])) for k in (0, 8, 16))


def extract(directory):
    """Recompute compact count data directly from 16 unmodified text matrices."""
    output = StringIO()
    wr = csv.writer(output, lineterminator='\n')
    wr.writerow(['frame', 'client', 'zero', *[f'ms{t}' for t in BUDGETS]])
    blobs = []
    for i in FRAMES:
        data = (directory / f'SeattleData_{i}').read_bytes()
        blobs.append(data)
        matrix = [line.split() for line in data.decode().splitlines()]
        assert len(matrix) == 99 and all(len(row) == 99 for row in matrix)
        for j, row in enumerate(matrix[24:], 25):
            values = [1000*Q(t) for t in row[:24]]
            assert min(values) >= 0
            zero = ''.join(str(values[k:k+8].count(0)) for k in (0, 8, 16))
            wr.writerow([i, j, zero, *panel_strings(values)])
    digest = sha256(b''.join(blobs)).hexdigest()
    assert digest == '9729e29345289657fe74353f790dfd20ab99d5f9d5d9f3f5cb04956e3eb663f0', digest
    return output.getvalue()


def study(data):
    rows = list(csv.DictReader(StringIO(data)))
    assert [(int(v['frame']), int(v['client'])) for v in rows] == list(product(FRAMES, range(25, 100)))
    parsed = []
    for row in rows:
        z, *h = [tuple(map(int, row[key])) for key in ['zero', *[f'ms{t}' for t in BUDGETS]]]
        for j in range(3):
            assert all(len(v) == 3 for v in [z, *h])
            assert all(a[j] >= b[j] for a, b in zip(h, h[1:])) and z[j]+h[0][j] <= 8
        parsed.append((int(row['frame']), z, h))
    print("Off-diagonal zeros:", sum(sum(z) for _, z, _ in parsed))
    out = StringIO()
    wr = csv.writer(out, lineterminator='\n')
    wr.writerow(['ms', 'zero_late', 'windows', 'late', 'uniform3', 'spread3', 'A311', 'B131',
                 'diff_A_B', 'frames_A_lower', 'frames_A_higher', 'min_frame_diff', 'max_frame_diff', 'AB_lower', 'AB_upper'])
    # Range of the signed comparison conditional on counts in the first
    # two pools only. The last count has affine effect on either policy.
    limits = {}
    for a, b in product(range(9), repeat=2):
        gaps = [query(A, (a, b, c))-query(B, (a, b, c)) for c in range(9)]
        assert all(8*g == (8-i)*gaps[0]+i*gaps[8] for i, g in enumerate(gaps))
        limits[a, b] = (min(gaps), max(gaps))
    for b, t in enumerate(BUDGETS):
        for flag in (0, 1):
            by_frame = Counter()
            u = v = a = c = late = lo = hi = 0
            for i, z, h in parsed:
                x = tuple(y+flag*w for y, w in zip(h[b], z))
                late += sum(x)
                left, right = limits[x[:2]]
                lo += left
                hi += right
                u += Q(sum(hits(24, 3, sum(x))[2:]), comb(24, 3))
                v += query((1, 1, 1), x)
                aa, cc = query(A, x), query(B, x)
                a += aa
                c += cc
                by_frame[i] += (aa-cc)/75
            diff = list(by_frame.values())
            assert sum(diff)/len(diff) == (a-c)/len(rows)
            stats = [x/len(rows) for x in (u, v, a, c, a-c)]
            tail = [sum(x<0 for x in diff), sum(x>0 for x in diff), min(diff), max(diff)]
            assert lo <= a-c <= hi
            tail.extend([lo/len(rows), hi/len(rows)])
            wr.writerow([t, flag, len(rows), late, *stats, *tail])
            print(t, flag, late, *[round(100*float(s), 6) for s in stats],
                  *tail[:2], *(round(100*float(x), 6) for x in tail[2:]))
    return out.getvalue()


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--upstream', type=Path)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O")
    check_original()
    check_extension()
    slope = Q(13, 5244)
    assert cost_for_tolerance(slope) == 8 and cost_for_tolerance(slope, strict=True) > 8
    assert cost_for_tolerance(Q(10, 1_000_000)/Q(6, 25)) == 21
    print("All 99 extension rows and two sharp design thresholds checked")
    check_witnesses()
    assert check_rank((8, 8, 8), [(3, 2), (5, 3), (7, 4)]) == [217, 239, 239, 244, 258]
    for caps in [(1, 3), (2, 3, 4), (1, 1, 2, 2)]:
        for h in (1, 2):
            check_rank(caps, [(k, 1 if h == 1 else k) for k in range(len(caps), sum(caps)+1)])
    count_file, summary = ROOT/'seattle.csv', ROOT/'placements.csv'
    if args.upstream:
        data = extract(args.upstream)
        if args.check:
            assert count_file.read_text() == data
        else:
            count_file.write_text(data)
    output = study(count_file.read_text())
    if args.check:
        assert summary.read_text() == output
    else:
        summary.write_text(output)


if __name__ == '__main__':
    main()
