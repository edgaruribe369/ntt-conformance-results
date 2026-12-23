# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Construct calendars with prescribed unique rejecting sets and test them.

All positions in the returned obstruction use one-based ranks. The proof
uses a word over step lengths 1 and k. Checked ranks are named in advance.
Run alongside solver.py with Python 3.10+. All inputs here are constructed.
"""
from collections import Counter
from itertools import combinations
import json
import solver


def words(d, k):
    """All step words of total length d with letters 1 and k."""
    if d == 0:
        yield ()
    for step in (1, k):
        if d >= step:
            for suffix in words(d-step, k):
                yield (step,)+suffix


def tight(word, k):
    """Telescoping delays of 5 per rank, attained only along this word."""
    if not word or k < 2 or any(step not in (1, k) for step in word):
        raise ValueError('nonempty word on {1,k}, k >= 2 required')
    d = 0
    omit, marks = set(), []
    previous = None
    for step in word:
        if d and previous != step:
            marks.append(d+1)
        previous = step
        d += step
        bad = 2 if step == 1 else 3
        omit.update(range(5*d-bad, 5*d))
    t = tuple(x for x in range(5*d) if x not in omit)
    return (t, d+1, 3, k, 5*k-3), tuple(marks)


def maximum(d, k):
    """Parameters attaining the universal ceiling for r=d+1."""
    q, c = divmod(d, k+1)
    return tight((1, k)*q+(1,)*c, k)


def check_exact(params, expected):
    marks = solver.minimum(*params, base=1)
    if marks != expected:
        raise AssertionError((params, expected, marks))
    greedy = solver.switches(*params, base=1)
    if greedy != expected:
        raise AssertionError(('switch path', params, expected, greedy))
    if solver.witness(*params, marks=expected, base=1) is not None:
        raise AssertionError(('should reject', params, expected))


def check():
    totals = Counter()
    for k in range(2, 7):
        for d in range(1, 11):
            for word in words(d, k):
                params, required = tight(word, k)
                check_exact(params, required)
                totals['words'] += 1
                if len(required) > solver.ceiling(d+1, k):
                    raise AssertionError(('ceiling exceeded', k, d))
                need = set(required)
                rejected = 0
                for b in range(d):
                    for marks in combinations(range(2, d+1), b):
                        possible = solver.witness(*params, marks=marks, base=1)
                        if (possible is None) != need.issubset(marks):
                            raise AssertionError((k, word, required, marks))
                        rejected += int(possible is None)
                        totals['mark_sets'] += 1
                if rejected != 2**(d-1-len(required)):
                    raise AssertionError(('wrong count', word))
                totals['rejecting_sets'] += rejected
    for k in range(2, 16):
        for d in range(1, 81):
            params, required = maximum(d, k)
            if len(required) != solver.ceiling(d+1, k):
                raise AssertionError(('attainment', k, d))
            check_exact(params, required)
            totals['ceiling_cases'] += 1
    # Earlier sharp family, reproduced directly rather than via the new masks.
    for m in range(1, 26):
        t = [12*i+x for i in range(m) for x in (0, 1, 3, 5, 7)]
        counts = solver.spectrum(t, 4*m, 2, 2, 5, base=1)
        if counts != (None,)*(3*m)+tuple(range(2*m-1, 0, -2)):
            raise AssertionError(('block formula', m, counts))
        totals['prior_counts'] += len(counts)
    # If a shorter prefix has already failed, its certificate stays valid.
    t = (0, 1, 2, 4, 5, 6, 12, 13, 14, 16, 17, 18)
    if solver.spectrum(t, 8, 2, 2, 5, 1) != (None,)*6+(1, 1):
        raise AssertionError('prefix carry')
    return dict(totals)


if __name__ == '__main__':
    print(json.dumps(check(), indent=2, sort_keys=True))
