# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent path enumeration and exact polynomial integration. No network calls."""
from collections import Counter
from fractions import Fraction as F
from json import dumps, loads
from pathlib import Path
import sys


def patterns(slots, h):
    """Full polling calendars, with independent waits pre-drawn before decisions."""
    # Each integer Retry-After determines how many visits separate polls.
    counts = Counter((s+h-1)//h for s in range(17280, 25920))
    assert set(counts) <= {1, 2}
    total = sum(counts.values())
    # A random visit in a stationary calendar length-biases the initial gap.
    # A gap of length g permits offsets 0,...,g-1 until the next poll.
    size = sum(g*n for g,n in counts.items())
    first = Counter()
    for g,n in counts.items():
        for k in range(g):
            first[k] += n

    def extend(prefix, pos, weight):
        if pos >= slots:
            yield prefix, weight
        elif pos+1 == slots:
            yield prefix+(pos,), weight
        else:
            for g,n in counts.items():
                yield from extend(prefix+(pos,), pos+g, weight*F(n,total))

    for k,n in first.items():
        yield from extend((),k,F(n,size))


def path_stats(path, w, a, h):
    """Integrate one deterministic poll path over phase u in [0,h).

    Survival through prior decisions is the polynomial P(u) on [0,b)
    and zero elsewhere. Every unsuccessful poll contributes one linear
    factor. Every unsuccessful suppressed visit imposes a support cutoff.
    """
    b, poly = F(h), [F(1)]
    mean, late, fallback, polls = F(h,2), F(0), F(0), F(0)
    i = 0
    while b > 0:
        stamp = i*h

        def prob(lo, hi):
            return sum(c*(hi**j-lo**j)/j for j,c in enumerate(poly,1))/h

        # All remaining clients decide on their first visit at/after the end.
        lower = max(0,w-stamp)
        if lower < b:
            late += prob(lower,b)
        if i in path:
            polls += prob(0,b)
            b = min(b, lower)
            # Multiply by 1 - (stamp + u)/w on the surviving interval.
            poly = [((w-stamp)*c-d)/w
                    for c,d in zip(poly+[0], [0]+poly)]
        else:
            cutoff = min(b,max(0,a-stamp))
            fallback += prob(cutoff,b)
            b = cutoff
        # E[U+h*K] = h/2 + h times the sum of tail probabilities of K.
        if b:
            mean += h*prob(0,b)
        i += 1
    return mean/3600, late, fallback, polls


def verify(folder):
    records = loads((folder/'phases.json').read_text())['cases']
    rows = loads((folder/'issuer'/'issuer.json').read_text())['windows']
    fixtures = {(r['hours'],r['lag']):(r['start'],r['end']) for r in rows}
    cases = {(H,B,h) for H,B in fixtures for h in (4,6,8,12)}
    assert len(cases) == len(records) == 32
    count = 0
    names = ('mean_hours','at_or_after_end','via_default','expected_polls')
    for row in records:
        key = row['lifetime_hours'], row['lag_seconds'], row['every_hours']
        cases.remove(key)
        start,end = fixtures[key[:2]]
        w,h = end-start, key[2]*3600
        life = key[0]*3600-1
        a = (F(life,2) if life < 864000 else F(2*life,3))-start
        assert 0 < a < w == row['width_seconds'] and a == F(row['fallback_at'])
        paths = list(patterns((w+h-1)//h+1,h))
        assert sum(p for _,p in paths) == 1
        count += len(paths)
        exact = [F(0)]*4
        for path,p in paths:
            for j,v in enumerate(path_stats(path,w,a,h)):
                exact[j] += p*v
        assert exact == [F(row[k]) for k in names], (key,exact)
    assert not cases
    return dict(fixtures=len(records), weighted_calendars=count,
                exact_metric_comparisons=len(names)*len(records))


if __name__ == '__main__':
    print(dumps(verify(Path(sys.argv[1] if len(sys.argv)>1 else '.')),indent=2))
