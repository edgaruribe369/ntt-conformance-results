"""Minimize worst-case sibling digest counts for a fixed, complete interval partition."""
from functools import cache
from itertools import accumulate
import argparse
import json


def left(n):
    return 1 << ((n-1).bit_length()-1)


def height(n):
    return (n-1).bit_length()


@cache
def internal(n):
    """Marginal internal counts and a nested maximizing order of positions."""
    if n == 1:
        return ((0, 0),)
    l = left(n)
    pairs = list(internal(l)) + [(d, i+l) for d, i in internal(n-l)]
    pairs.sort(key=lambda e: (-e[0], e[1]))
    d, i = pairs[0]
    pairs[0] = d+1, i
    return tuple(pairs)


def spectrum(widths):
    entries = []
    start = 0
    for n in widths:
        for j, (d, i) in enumerate(internal(n)):
            entries.append((d-int(j > 0), start+i))
        start += n
    return sorted(entries, key=lambda e: (-e[0], e[1]))


def curve(widths):
    return list(accumulate((d for d, _ in spectrum(widths)), initial=0))


def equalize(n, m):
    sizes = [n]
    for _ in range(m-1):
        i = sizes.index(max(sizes))
        l = left(sizes[i])
        sizes[i:i+1] = [l, sizes[i]-l]
    return tuple(sizes)


@cache
def rewards(n, r, t, limit):
    """Max reward with exactly r splits, return the best left budget as witness."""
    if not r:
        return (0, None) if height(n) <= limit else (-n*2, None)
    a = left(n)
    b = n-a
    span = 1 << limit
    least_left, least_right = (a-1)//span, (b-1)//span
    best, split = max((rewards(a, i, t, limit)[0]+rewards(b, r-1-i, t, limit)[0], i)
                      for i in range(max(least_left, r-b), min(a, r-least_right)))
    return best + (height(b) <= t <= height(a)), split


def recover(n, r, t, limit):
    if r == 0:
        return (n,)
    a = left(n)
    i = rewards(n, r, t, limit)[1]
    return recover(a, i, t, limit) + recover(n-a, r-1-i, t, limit)


@cache
def excess(n, t):
    # All the way down to singletons the terminal marginal list is all zero.
    if t == -1:
        return n
    if n == 1 or t >= height(n):
        return 0
    a = left(n)
    b = n-a
    return excess(a, t) + excess(b, t) + (height(b) <= t <= height(a))


def plan(n, m, k, upto=False, limit=None):
    if not 1 <= k <= n or not 1 <= m <= n:
        raise ValueError('require 1 <= records requested and slots <= archive size')
    limit = height(n) if limit is None else min(height(n), limit)
    if limit < 0 or m*(1 << limit) < n:
        raise ValueError('singleton limit infeasible')
    value, t = min((k*t + excess(n, t) - rewards(n, m-1, t, limit)[0], t)
                   for t in range(0 if upto else -1, height(n)+1))
    return value, recover(n, m-1, t, limit), t


def prefix_cost(p, depth):
    if p == 0:
        return 0
    x = p-1
    rest = x >> (depth+1)
    return 2*x - x.bit_count() + depth+1 - (2*rest - rest.bit_count())


def count_at_depth(depth, r, forced=0):
    lo, hi = 0, min(1 << depth, r)+1
    while lo+1 < hi:
        mid = (lo+hi)//2
        if prefix_cost(mid, depth-forced) <= r:
            lo = mid
        else:
            hi = mid
    return lo


def perfect(h, m, k, upto=False, limit=None):
    """No expansion of the 2**h positions needed. Return (cost, threshold)."""
    if h < 0 or not 1 <= k <= 1 << h or not 1 <= m <= 1 << h:
        raise ValueError('invalid height, record count or slot count')
    forced = 0 if limit is None else max(0, h-limit)
    if forced > h or m < 1 << forced:
        raise ValueError('singleton limit infeasible')
    options = [(k*h, h)]
    if not upto:
        options.append(((1 << h)-k, -1))
    for depth in range(h):
        t = h-1-depth
        p = 1 << depth if depth < forced else count_at_depth(depth, m-(1 << forced), forced)
        options.append((k*t + (1 << depth) - p, t))
    return min(options)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument('--records', type=int, help='size for explicit plan (up to 65536)')
    g.add_argument('--height', type=int, help='perfect archive, return cost only')
    p.add_argument('--slots', type=int, required=True)
    p.add_argument('--batch', type=int, required=True)
    p.add_argument('--up-to', action='store_true')
    p.add_argument('--singleton', type=int, help='maximum helper digests for any one record')
    args = p.parse_args()
    m, k, upto = args.slots, args.batch, args.up_to
    try:
        if args.height is not None:
            if not 0 <= args.height <= 256:
                p.error('use height 0 through 256')
            cost, t = perfect(args.height, m, k, upto, args.singleton)
            details = {}
        else:
            n = args.records
            if not 1 <= n <= 65536 or m > 512:
                p.error('explicit plan supports up to 65536 records and 512 slots')
            cost, widths, t = plan(n, m, k, upto, args.singleton)
            pairs = spectrum(widths)[:k]
            chosen = sorted(i for d, i in pairs if d >= 0 or not upto)
            details = dict(interval_lengths=widths, witness_positions=chosen)
    except ValueError as exc:
        p.error(str(exc))
    print(json.dumps(dict(worst_digests=cost, bytes_at_32=32*cost, threshold=t,
                          **details)))


if __name__ == '__main__':
    main()
