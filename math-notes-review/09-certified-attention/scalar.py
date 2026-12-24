"""Exact scalar attention with integer distances, rational values and integer base.

Each tuple is (values, minimum distance, maximum distance, sum or None).
All blocks use the same base. Fractions are reduced automatically.
"""
from fractions import Fraction as F
from heapq import heappop, heappush


def _parse(block, base):
    v, a, b, total = block
    v = tuple(map(F, v))
    if type(base) is not int or base < 2 or not v:
        raise ValueError('need a base >= 2 and a nonempty block')
    if type(a) is not int or type(b) is not int or not 0 <= a <= b:
        raise ValueError('bad distance bounds')
    if total is not None and (type(total) is not int or not len(v)*a <= total <= len(v)*b):
        raise ValueError('infeasible total')
    return v, a, b, total


def maximize(block, t=0, base=2):
    """Witness maximizing sum (v_i-t)*base**(-d_i). Exact for rational t,v."""
    v, a, b, total = _parse(block, base)
    t = F(t)
    if total is None:
        return tuple(b if x < t else a for x in v)
    d = [a]*len(v)
    r = total-a*len(v)
    # A common positive factor has been removed from every marginal benefit.
    pending = [(x-t, i) for i, x in enumerate(v) if x < t]
    pending.sort()
    while pending and r:
        neg, i = heappop(pending)
        d[i] += 1
        r -= 1
        if d[i] < b:
            heappush(pending, (neg/base, i))
    for x, i in sorted((x, i) for i, x in enumerate(v) if x >= t):
        add = min(b-a, r)
        d[i] += add
        r -= add
    assert r == 0 and sum(d) == total
    return tuple(d)


def evaluate(blocks, ds, base=2):
    num = den = F(0)
    for block, d in zip(blocks, ds, strict=True):
        v, l, u, s = _parse(block, base)
        if not all(l <= x <= u for x in d) or (s is not None and sum(d) != s):
            raise ValueError('invalid witness')
        for val, x in zip(v, d, strict=True):
            wt = F(1, base**x)
            num += val*wt
            den += wt
    return num, den


def events_bound(blocks):
    # Sign changes plus at most (2h-1) distinct pairwise crossings per pair.
    events = 0
    for v, a, b, t in blocks:
        n = len(v)
        events += n
        if t is not None and b>a:
            events += n*(n-1)//2*(2*(b-a)-1)
    return 2*events+3


def top(blocks, base=2):
    """Return exact maximum normalized scalar, attaining distances, solve count."""
    blocks = tuple(_parse(p, base) for p in blocks)
    t = min(min(v) for v, *_ in blocks)
    for step in range(1, events_bound(blocks)+1):
        ds = tuple(maximize(p, t, base) for p in blocks)
        num, den = evaluate(blocks, ds, base)
        if num == t*den:
            return t, ds, step
        assert num > t*den
        t = num/den
    raise ArithmeticError('exceeded event bound')


def interval(blocks, base=2):
    blocks = tuple(blocks)
    rev = [(tuple(-F(x) for x in v), a, b, t) for v,a,b,t in blocks]
    hi, _, sh = top(blocks, base)
    neg, _, sl = top(rev, base)
    return -neg, hi, max(sl, sh)
