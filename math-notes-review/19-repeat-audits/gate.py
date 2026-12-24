"""Sharp joint risk for a mandatory gate after r independent paired censuses.

Issue iff all r censuses were stable. The target is issuance AND a miss in
the next campaign. This does not bound the conditional risk given issuance.
All inputs are theoretical, with exactly three failed identities per date
in the four-archive fixture. No census or archive data are collected here.
"""
import argparse
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as Q
from functools import lru_cache
from io import StringIO
import json
from random import Random

from design import plans, choose, validate
from frontier import ROOT, ROWS, COLS, S, M, confirm, endpoints, payoff, compact
from paired import miss

STABLE = Q(1, 28)
DRIFT = Q(9, 112)
FRESH = Q(25, 256)
CUTOFF = (Q(1, 20) - STABLE) / DRIFT
CROSS = (FRESH - STABLE) / DRIFT


def check_count(r):
    if type(r) is not int or r < 0:
        raise ValueError('r must be a nonnegative integer')


def combine(p, q, t):
    """Mix sparse distributions with weights 1-t and t."""
    assert 0 <= t <= 1
    out = Counter()
    for dist, weight in ((p, 1-t), (q, t)):
        for i, v in dist.items():
            out[i] += v * weight
    assert min(out.values()) >= 0 and sum(out.values()) == 1
    return {i: w for i, w in sorted(out.items()) if w}


@lru_cache(None)
def certificates():
    data = json.loads((ROOT/'frontier.json').read_text())
    with redirect_stdout(StringIO()):
        confirm(data)
    lower = {}
    for row in data['lower']:
        x = Q(row['beta'])
        law = Counter()
        for i, j, w in row['pairs']:
            law[i] += (1-x) * Q(w)
            law[j] += x * Q(w)
        lower[x] = law
    pieces = []
    for row in data['upper']:
        left, right, s, t = (Q(row[k]) for k in ('left','right','stable','unrestricted'))
        plan = {int(i): Q(w) for i, w in row['weights'].items()}
        pieces.append((left, right, s, t-s, plan))
    return pieces, lower


def peak(r, s, d, lo=Q(0), hi=Q(1)):
    """Maximize (1-b)^r (s + d b) over [lo,hi], for d >= 0."""
    assert d >= 0 and 0 <= lo <= hi <= 1
    b = hi if r == 0 else lo
    if r and d:
        b = max(lo, min(hi, (d-r*s)/((r+1)*d)))
    return (1-b)**r * (s+d*b), b


def optimize(r):
    """Return joint optimum, extremal change bound, schedule and history weights.

    Dictionary keys are zero-based indices into ROWS and COLS. The schedule
    applies only on issuance. The lower law uses uniform random relabeling.
    """
    check_count(r)
    pieces, lower = certificates()
    value, x = max(peak(r, s, d, a, b) for a, b, s, d, _ in pieces)
    active = [p for p in pieces if p[0] <= x <= p[1]]
    a, b, s, d, p = active[0]
    v = s + d*x
    # At a corner take a convex combination producing the stationary slope.
    if 0 < x < 1:
        target = r*v/(1-x)
        _, _, _, e, q = active[-1]
        assert e <= target <= d
        if e < d:
            p = combine(p, q, (d-target)/(d-e))
    # Re-price the actual mixed schedule against all histories.
    start, end = endpoints(p)
    assert peak(r, start, end-start)[0] == value

    # Mix the two endpoint dual laws. The next trial is independent of the
    # previous censuses, so the lower bound holds for every issued plan,
    # even one selected using the identities in those censuses.
    law = combine(lower[a], lower[b], (x-a)/(b-a))
    change = sum(w for j, w in law.items() if j not in S)
    worst = min(sum(line[j]*w for j, w in law.items()) for line in M)
    assert change <= x and worst == v and (1-change)**r * worst == value
    return value, x, p, law


def robust(r, b):
    """Sharp risks at actual change probability b for the fixed robust policy.

    Return the probability of issuance, joint issuance-and-miss, and overall
    miss with a fresh fallback. The same pair of histories attains all bounds.
    """
    check_count(r)
    b = Q(b)
    if not 0 <= b <= 1:
        raise ValueError('b must lie in [0,1]')
    issue = (1-b)**r
    joint = issue * (STABLE + DRIFT*b)
    return issue, joint, joint + (1-issue)*FRESH


def fixed_peaks(r):
    """Worst joint and worst fallback risk, each paired with its maximizer."""
    check_count(r)
    joint = peak(r, STABLE, DRIFT)
    extra, x = peak(r, STABLE-FRESH, DRIFT)
    return joint, (FRESH+extra, x)


def check_fixed():
    # These two histories simultaneously attain the robust and fresh bounds.
    one = plans('fresh')
    def single(z):
        return sum(w * miss(4, t, z) for t, w in one.items())
    fresh = []
    for history in COLS:
        a, b, _ = zip(*history)
        fresh.append(single(a)*single(b))
    y = payoff({ROWS.index(p): w for p, w in plans('robust').items()})
    assert max(fresh) == FRESH
    assert max(y[j] for j in S) == STABLE
    assert max(y[j] for j in range(len(COLS)) if j not in S) == STABLE+DRIFT
    for name, rate in [('000 000 000 333', STABLE), ('000 000 030 300', STABLE+DRIFT)]:
        j = list(map(compact, COLS)).index(name)
        assert y[j] == rate and fresh[j] == FRESH
    assert CUTOFF == Q(8,45) and CROSS == Q(37,48)
    assert (1-CUTOFF)**16 < Q(1,20) < (1-CUTOFF)**15
    assert fixed_peaks(1)[0] == (Q(169,4032), Q(5,18))
    assert fixed_peaks(2)[0] == (Q(2197,61236), Q(1,27))
    assert fixed_peaks(3)[0] == (STABLE, Q(0))
    for r in range(21):
        (joint, x), (total, z) = fixed_peaks(r)
        assert joint == robust(r, x)[1] and total == robust(r, z)[2]
        assert z == (1+r*CROSS)/(1+r) and total > FRESH


def draw(p, rng):
    """Draw an issued schedule from optimize(r)[2] using a research RNG."""
    blocks = list(ROWS[choose(p, rng)])
    rng.shuffle(blocks)
    dates = [[], []]
    for i, (a,b,c) in enumerate(blocks):
        units = list(range(4*i, 4*i+4))
        rng.shuffle(units)
        dates[0].extend(units[:a])
        dates[1].extend(units[:c]+units[a:a+b-c])
    if rng.randrange(2):
        dates.reverse()
    days = tuple(tuple(sorted(day)) for day in dates)
    validate('robust', days)  # same per-date constraints for all small designs
    return days


def display(rate):
    # Large r can exceed the interpreter's limit on decimal conversions.
    # Preserve exact ratios without changing the global safety setting.
    try:
        return str(rate)
    except ValueError:
        return f'{rate.numerator:#x}/{rate.denominator:#x}'


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('r', type=int, nargs='*', default=[1,2,3,16,19],
                        help='numbers of prior paired censuses')
    parser.add_argument('--seed', type=int, help='draw one example after issuance')
    parser.add_argument('--change', type=Q, help='actual change probability, e.g. 1/5')
    parser.add_argument('--dual', action='store_true', help='also print lower history law')
    args = parser.parse_args()
    check_fixed()
    print('Fixed robust: 5% cutoff', CUTOFF, 'fresh crossover', CROSS)
    expected = {0: (FRESH, Q(1)), 1: (Q(169,4032), Q(5,18)),
                2: ((1-Q(12,71))**2 * (STABLE+DRIFT*Q(12,71)), Q(12,71)),
                3: ((1-Q(8,59))**3 * (Q(1,40)+Q(23,160)*Q(8,59)), Q(8,59)),
                19: (Q(1,72), Q(0))}
    for r in args.r:
        value, x, p, law = optimize(r)
        if r in expected:
            assert (value, x) == expected[r]
        if r >= 19:
            assert (value, x) == (Q(1,72), Q(0))
        print('r', r, 'optimal joint', value, 'decimal', float(value), 'change bound', x)
        print('  issued schedule', {compact(ROWS[i]):str(w) for i,w in p.items()})
        if args.dual:
            print('  lower law', {compact(COLS[i]):str(w) for i,w in law.items()})
        if args.seed is not None:
            print('  example dates', draw(p, Random(args.seed)))
        (j, u), (t, v) = fixed_peaks(r)
        print('  fixed robust joint', j, 'at', u, 'with fresh fallback', display(t), 'at', v)
        print('  supremum of unjustified fixed robust issuance', display((1-CUTOFF)**r))
        if args.change is not None:
            print('  fixed robust at', args.change, 'issue / joint / with fallback',
                  *map(display, robust(r, args.change)))


if __name__ == '__main__':
    main()
