# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact mismatch certificate for the balanced two-slot plan.

An urn consists of independent binary draws before we condition on its total.
An independent flag per cell selects the common urn or its live/reference
alternative. We sum over all flag sets at each degree h without normalizing.
The tests concern the ordered release mask, not just the number of releases.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json
from math import comb
from pathlib import Path
import sys

import numpy as np


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


@lru_cache(None)
def response(labels, raw, outside):
    """Read the exact balanced plan, then select positions as in release().

    raw[g] is a two-bit mask in slot order. Outside the union of both
    patterns, a zero makes both laws empty. Otherwise only the singleton
    count truncated at two matters. Return eight times the ordered law.
    """
    totals = tuple(x.bit_count() for x in raw) + (1,)*outside
    if 0 in totals:
        return (8, 0, 0, 0)
    groups = sorted(set(labels))
    sizes = tuple(labels.count(g) for g in groups)
    slots = [[i for i, v in enumerate(labels) if g == v and (raw[g] >> i) & 1]
             for g in groups]
    kernel = plan(sizes, tuple(totals[g] for g in groups), tuple(sorted(totals)[:2]))
    row = kernel[tuple(map(len, slots))]
    out = [F(0)]*4
    for y, mass in row.items():
        if not mass:
            continue
        check(all(0 <= r <= len(s) for r, s in zip(y, slots)), 'padding')
        if sum(y) == 0:
            out[0] += mass
        elif sum(y) == 2:
            out[3] += mass
        else:
            group = slots[y.index(1)]
            for i in group:
                out[1 << i] += mass / len(group)
    check(sum(out) == 1 and min(out) >= 0, 'kernel mass')
    check(all((8*x).denominator == 1 for x in out), 'kernel denominator')
    return tuple(int(8*x) for x in out)


def symmetry():
    """Only the relative order of two active group names can affect plan()."""
    cases = 0
    for m in (1, 2):
        for raw in product(range(4), repeat=m):
            for k in range(3):
                s = (0, m-1)
                v = response(s, raw, k)
                check(v == response(s[::-1], raw[::-1], k), 'group swap')
                swapped = tuple((0, 2, 1, 3)[x] for x in raw)
                check((v[0], v[2], v[1], v[3]) == response(s[::-1], swapped, k),
                      'slot swap')
                cases += 1
    return cases


def representative(s, t):
    """Relabel groups by order of appearance, exchange patterns or slots."""
    def canonical(w):
        names = list(dict.fromkeys(w))
        return tuple(names.index(x) for x in w)

    return min(canonical(a+b) for a, b in
               ((s, t), (t, s), (s[::-1], t[::-1]), (t[::-1], s[::-1])))


@lru_cache(None)
def urn_rows(live_slots, sizes):
    """Four times the conditional raw mask probabilities, summed by h.

    Each cell requests one draw from an urn of size at most two. The
    probability of a *specific* ordered pair has denominator dividing four.
    """
    states = list(product(*(range(n+1) for n in sizes)))
    rows = np.zeros((3, len(states), 4), dtype=np.int64)
    for flags in range(4):
        h = flags.bit_count()
        urn = tuple(0 if not (flags >> i) & 1 else 1 if i in live_slots else 2
                    for i in range(2))
        for j, totals in enumerate(states):
            for raw in range(4):
                p = F(4)
                for u, (n, d) in enumerate(zip(sizes, totals)):
                    ell = urn.count(u)
                    r = sum((raw >> i) & 1 for i in range(2) if urn[i] == u)
                    p *= F(comb(n-ell, d-r), comb(n, d)) if 0 <= d-r <= n-ell else 0
                check(p.denominator == 1, 'urn denominator')
                rows[h, j, raw] += int(p)
    check(np.all(rows.sum(2) == np.array([4, 8, 4])[:, None]), 'urn mass')
    return rows


def coefficients(labels, sizes):
    """Contract one raw row at a time, adding its flag count to h.

    Array axes are h, unprocessed raw masks, processed urn totals, outside
    class, output mask. Every mass is nonnegative and after j rows at most
    8*4**j*C(2*j,j) <= 143360. Signed 64-bit arithmetic suffices throughout.
    """
    m = len(sizes)
    raw_rows = [[response(labels, raw, k) for k in range(3)]
                for raw in product(range(4), repeat=m)]
    a = np.array(raw_rows, dtype=np.int64).reshape((1,)+(4,)*m+(3, 4))
    for g, dims in enumerate(sizes):
        row = urn_rows(tuple(i for i, x in enumerate(labels) if x == g), dims)
        # h > 2m-4 is automatic from the total mass, so omit these degrees.
        count = min(len(a)+2, 2*m-3)
        out = np.zeros((count,) + a.shape[2:-2] + (row.shape[1], 3, 4), dtype=np.int64)
        for j in range(3):
            length = min(len(a), count-j)
            v = np.tensordot(a[:length], row[j], axes=([1], [1]))
            out[j:j+length] += np.moveaxis(v, -1, -3)
        a = out
    for h, row in enumerate(a):
        check(np.all(row.sum(-1) == 8*4**m*comb(2*m, h)), 'degree mass')
    return a


def certify(word):
    m = len(set(word))
    s, t = word[:2], word[2:]
    sizes = tuple((2, max(s.count(g), t.count(g)), 2-min(s.count(g), t.count(g)))
                  for g in range(m))
    gap = coefficients(s, sizes) - coefficients(t, sizes)
    bounds, maxima = [], []
    for h, row in enumerate(gap):
        bound = comb(2*m, h) - comb(2*m-4, h)
        peak = F(int(np.abs(row).sum(-1).max()), 2*8*4**m)
        check(peak <= bound, ('excess', word, h, peak, bound))
        bounds.append(bound)
        maxima.append(str(peak))
    return {'pair': ''.join(chr(65+g) for g in s)+'/'+''.join(chr(65+g) for g in t),
            'urn_sizes': sizes, 'cases_per_degree': int(gap[0].size//4),
            'bounds': bounds, 'maximum_half_l1': maxima}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--controllers', type=Path,
                        default=Path(__file__).resolve().parent.parent/'multigroup-routing',
                        help='directory containing balanced.py and its dependencies')
    args = parser.parse_args()
    if not (args.controllers/'balanced.py').is_file():
        parser.error('use --controllers to select the directory containing balanced.py')
    sys.path.insert(0, str(args.controllers.resolve()))
    global plan
    from balanced import plan
    cases = symmetry()
    # For <=2 groups in the union, all clean flags already give the bound.
    words = sorted({representative(w[:2], w[2:])
                    for w in product(range(4), repeat=4) if len(set(w)) >= 3})
    results = [certify(w) for w in words]
    print(json.dumps({'symmetry_cases': cases, 'outside_singleton_classes': ['0', '1', '2+'],
                      'degrees': 'h = 0 through 2m-4 inclusive',
                      'coefficient_cases': sum(r['cases_per_degree']*len(r['bounds'])
                                               for r in results),
                      'patterns': results}, indent=2))


if __name__ == '__main__':
    main()
