# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent end-to-end oracle for compare.encode, compare.batch and allpairs.

Run alongside compare.py and the compiled allpairs (or pass that folder).
This test compares the four scores at budgets 0, 1, 2 and 3. It enumerates
histories of every length and directly intersects sets of shared times.
All clocks are constructed. No archive, network or timing data is required.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
from random import Random
import sys


def spaced(seq, gap):
    return all(y-x >= gap for x, y in zip(seq, seq[1:]))


def within(seq, k, width):
    # Every overfull half-open window can be shifted right to its first event.
    return all(sum(t <= x < t+width for x in seq) <= k for t in seq)


@lru_cache(maxsize=256)
def dense(span, r, gap, k, width):
    # Floor all timestamps. Integral lower bounds survive, positive gaps
    # preserve strict order and fixed eligible agreement times are unchanged.
    # Compress each mandatory gap by gap-1 solely to enumerate combinations.
    n = span+1-(r-1)*(gap-1)
    options = (tuple(x+i*(gap-1) for i, x in enumerate(seq))
               for seq in combinations(range(n), r))
    return [seq for seq in options if within(seq, k, width)]


def project(group, positions):
    return {tuple(s[p] for p in positions) for s in group}


def triples(t, g, k, w, base, stats):
    """For each budget list all triples surviving *every* chosen rank set."""
    # Translate to zero for reuse of the full-clock enumeration.
    x = tuple(u-t[0] for u in t)
    idx = {u: i for i, u in enumerate(x)}
    survivors = [[] for _ in range(4)]
    for r in range(2, len(x)+1):
        short, long = [], []
        for seq in combinations(x, r):
            if spaced(seq, g):
                short.append(seq)
            if spaced(seq, base) and within(seq, k, w):
                long.append(seq)
        if not short or not long:
            break  # Any longer histories would give prefixes of length r.
        full = dense(x[-1], r, g, k, w)
        if not full:
            break
        common = None
        for budget in range(4):
            for chosen in combinations(range(1, r-1), budget):
                pos = (0,)+chosen+(r-1,)
                shared = project(short, pos) & project(long, pos) & project(full, pos)
                pairs = {(idx[y[0]], idx[y[-1]]) for y in shared}
                stats['subset_projections'] += 1
                common = pairs if common is None else common & pairs
            survivors[budget].extend((i, j, r) for i, j in sorted(common))
    return survivors


def score(accepted, data):
    left, right, price, floor = data
    return max([floor]+[left[i]+right[j]+price*(r-2) for i, j, r in accepted])


def scenarios():
    # All calendars in [0,7] beginning at zero and with at least two points.
    for bits in range(1, 128):
        t = (0,)+tuple(i+1 for i in range(7) if bits & (1 << i))
        for args in ((1, 2, 0, 0), (1, 3, 6, 1), (2, 2, 5, 0),
                     (2, 2, 5, 1), (2, 2, 5, 2), (2, 3, 7, 1),
                     (3, 4, 4, 0), (3, 2, 8, 1), (4, 10, 18, 2)):
            yield t, args, False
    # Target every first/last pair on calendars with nontrivial inspection costs.
    for distance in (9, 10, 12):
        yield tuple(z+u for z in (0, distance) for u in (0, 1, 3, 5, 7)), (2, 2, 5, 1), True
    yield (0, 1, 4, 5, 6, 8, 11, 13, 15, 17, 18), (2, 4, 10, 1), True
    yield (0, 3, 5, 8, 9, 10, 11, 13, 14, 17, 19, 21), (3, 3, 10, 1), True
    yield (0, 2, 3, 5, 6, 7, 9, 11, 13, 14), (2, 3, 7, 1), True
    yield (0, 1, 2, 4, 5, 6, 12, 13, 14, 16, 17, 18), (2, 2, 5, 1), True


def rewards(n, targeted, rng):
    yield [1]*n, [1]*n, 1, 1
    for price in (0, 1, 11, 10**12):
        yield ([rng.randint(-25, 20) for _ in range(n)],
               [rng.randint(-11, 25) for _ in range(n)], price, rng.randint(-30, 12))
    # Exact large integers and a floor that dominates every crossing.
    yield [-10**15]*n, [10**15-37]*n, 3, 10**15
    if targeted:
        for i, j in combinations(range(n), 2):
            a, v = [0]*n, [0]*n
            a[i], v[j] = 1000, 1000
            yield a, v, 1, -1


def check(compare, binary):
    stats = Counter()
    rows, expected = [], []
    rng = Random(370621)
    for t, (g, k, w, base), targeted in scenarios():
        stats['calendar_rules'] += 1
        groups = triples(t, g, k, w, base, stats)
        for i, data in enumerate(rewards(len(t), targeted, rng)):
            offset = (0, -10**15, 10**15-t[-1], -14)[i % 4]
            y = tuple(x+offset for x in t)
            rows.append(compare.encode(y, data, base, g, k, w, 3))
            scores = [score(group, data) for group in groups]
            expected.append(scores)
            for j in range(3):
                if scores[j+1] < scores[j]:
                    stats['strict_improvements_at_'+str(j+1)] += 1
    actual = compare.batch(binary, rows)
    if len(actual) != len(expected):
        raise ArithmeticError('batch size')
    for idx, (want, got) in enumerate(zip(expected, actual)):
        if want != got:
            raise ArithmeticError((idx, rows[idx], want, got))
    stats.update(records=len(rows), score_checks=4*len(rows))
    unseen = [j for j in range(1, 4) if not stats['strict_improvements_at_'+str(j)]]
    if unseen:
        raise AssertionError(('no strict comparison', unseen))
    return dict(stats)


if __name__ == '__main__':
    folder = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parent
    sys.path.insert(0, str(folder))
    import compare
    print(json.dumps(check(compare, folder/'allpairs'), indent=2, sort_keys=True))
