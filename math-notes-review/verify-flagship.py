"""Independent reserve, timing and quorum checks for PUBLICATION-PLAN.md. Python 3.11+.

The threshold calculation reads no repository module or precomputed result.
A second calculation tests every possible first segment and destination.
The initial committed layout is menu[0]. Each item is (save slots, restart slots).
"""

from itertools import product
from math import isqrt, gcd, comb
from collections import Counter


def plateau(slack, menu):
    """First write cap at each job size first feasible at this slack."""
    c0 = min(c for c, _ in menu)
    low, high = min(r for _, r in menu), max(r for _, r in menu)
    if c0 < 1 or low < 0 or high - low > c0:
        raise ValueError("layout costs outside the sufficient spread bound")
    if slack <= menu[0][1]:
        return {}
    gains = []
    w = 2
    while True:
        extra = slack - min(w * c + r for c, r in menu)
        if extra <= 0:
            break
        gains.append(extra)
        w += 1
    m = len(gains)
    last = slack - menu[0][1] + sum(gains)
    answers = {}
    removed = 0
    loss = 0
    for gap in range(m + 1):
        while removed < m and loss + gains[m - 1 - removed] <= gap:
            loss += gains[m - 1 - removed]
            removed += 1
        answers[last - gap] = m - removed
    return answers


def exhaustive_first_actions(N, menu):
    """Exact minima by work, independent of the capacity expression.

    A failed save uses its write credit. Once the single interruption has
    occurred it is optimal to finish directly. On success re-optimize from
    the newly committed layout with one fewer credit. Each used save must
    advance work, so N-1 layers suffice. Identical adjacent layers for ALL
    smaller jobs and ALL layouts give a fixed point of the update.
    """
    prev = [[0] + [n + r for n in range(1, N + 1)] for _, r in menu]
    first = [0] * (N + 1)
    for budget in range(1, N):
        table = [[0] * (N + 1) for _ in menu]
        for n in range(1, N + 1):
            for i, (_, r) in enumerate(menu):
                v = n + r
                for j, (c, _) in enumerate(menu):
                    for k in range(1, n):
                        v = min(v, c + max(k + r, prev[j][n - k]))
                table[i][n] = v
            if table[0][n] < prev[0][n]:
                first[n] = budget
        if table == prev:
            break
        prev = table
    return {n: (prev[0][n], first[n]) for n in range(1, N + 1)}


def check(menu, N):
    truth = exhaustive_first_actions(N, menu)
    filled = {}
    for s in range(menu[0][1] + 1, N + menu[0][1] + 1):
        for n, b in plateau(s, menu).items():
            if n <= N:
                assert n not in filled
                filled[n] = s, b
        if N in filled:
            break
    assert filled == truth, (menu, N)
    return len(truth)


def all_checks():
    if not __debug__:
        raise RuntimeError("Enable assertions to run the verification")
    choices = tuple(product(range(1, 5), range(5)))
    menus = [menu for size in (1, 2) for menu in product(choices, repeat=size)
             if max(r for c, r in menu) - min(r for c, r in menu)
             <= min(c for c, r in menu)]
    menus.extend([((2, 2), (3, 0), (2, 1)),
                  ((34, 4), (31, 12)), ((5, 1), (4, 5), (5, 3))])
    total = sum(check(menu, 48) for menu in menus)
    print(len(menus), "ordered menus,", total, "minimum slack and first-cap pairs")
    # The paper's median plus three slots per row, with initial C.
    ex = ((34, 4), (31, 12))
    assert plateau(272, ex)[1000] == 7
    assert exhaustive_first_actions(1000, ex)[1000] == (272, 7)
    print("1,000 slots of work first match the unlimited optimum at 7 attempts")
    # Unit illustration: c=2, r=0, s=143 produces tail loss k squared.
    band = plateau(143, ((2, 0),))
    assert set(band) == set(range(4973, 5044))
    for n, b in band.items():
        assert b == 70 - isqrt(5043 - n)
    print("71 integer targets in the worked illustration,", band[5000], "attempts at n=5,000")
    # At c=2 and final gain 1, P(K>=k) = 1 - k**2/(m+1), truncated.
    for m in (1, 2, 15, 100, 1000, 10000):
        band = plateau(2*(m + 1) + 1, ((2, 0),))
        for k in range(isqrt(m) + 2):
            assert sum(m-b >= k for b in band.values()) == max(m + 1 - k*k, 0)
    print("Six finite tail distributions agree with exact counts")


def multiply(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            out[i+j] += u*v
    return out


def tails(n, rho, x):
    """Counts of panels failing each threshold. Each row has constant denominator."""
    poly = [1]
    for pool, take, down in zip(n, rho, x):
        poly = multiply(poly, [comb(down, k)*comb(pool-down, take-k)
                               for k in range(take+1)])
    for t in range(len(poly)-2, 0, -1):
        poly[t] += poly[t+1]
    return poly[1:]


def insert(rows, col):
    """Fraction-free incremental rank of integer rows."""
    for i, a in enumerate(col):
        if a == 0:
            continue
        if i not in rows:
            rows[i] = col
            return
        b = rows[i][i]
        h = gcd(a, b)
        for k in range(i, len(col)):
            col[k] = (b//h)*col[k] - (a//h)*rows[i][k]


def rank_check(n, s_list):
    """Calculate actual payoff ranks using anchored differences and total bins."""
    dim = len(n)
    N = sum(n)
    cells = list(product(*(range(x+1) for x in n)))
    index = {x:i for i, x in enumerate(cells)}
    positive = [x for x in cells if min(x)]
    m = Counter(map(sum, positive))
    masks = list(product((0, 1), repeat=dim))
    pos = [[index[tuple(a*b for a,b in zip(x, mask))] for mask in masks]
           for x in positive]
    signs = [(-1)**(dim-sum(mask)) for mask in masks]

    def anchored(f):
        # A function has zero mixed differences iff it is a sum of functions
        # each missing at least one coordinate, by inclusion-exclusion.
        return [sum(a*f[i] for a,i in zip(signs, group)) for group in pos]

    pivots = {}
    for t in range(N+1):
        insert(pivots, anchored([int(sum(x)==t) for x in cells]))
    start = len(pivots)
    for rho in cells:
        if sum(rho) in s_list:
            for tail in zip(*(tails(n, rho, x) for x in cells)):
                insert(pivots, anchored(tail))
    observed = len(pivots)-start
    predicted = sum(min(m[t], m[min(s for s in s_list if s>=t)])-1
                    for t in range(dim, max(s_list)+1))
    assert observed == predicted, (n, s_list, observed, predicted)
    return observed


def rank_suite():
    count = 0
    for n in [(1,3), (2,2), (2,4), (1,2,3), (2,2,2), (1,1,2,2)]:
        for i in range(len(n), sum(n)+1):
            for j in range(i, sum(n)+1):
                rank_check(n, sorted(set([i,j])))
                count += 1
    print(count, "small panel designs agree with exact rank calculations")
    print("Three pools of eight, all thresholds for 3,5,7:",
          rank_check((8,8,8), (3,5,7)), "additional counters")


def reserve_mix():
    """Replay every mixed-purchase candidate on every allowed calendar."""
    jobs = [(1,2,384), (3,4,416), (5,6,480), (7,8,352), (2,5,64), (4,8,96)]
    deficits = [volume-256 for _, _, volume in jobs[:4]]
    costs = []
    for p in range(max(deficits)+1):
        fixed = [max(0, gap-p) for gap in deficits]
        costs.append(2*sum(fixed) + 5*p)  # Twice the price at multiplier 5/2.
        for lost in range(9):  # zero denotes no loss
            pending = Counter()
            for t in range(1, 9):
                for first, last, vol in jobs:
                    if first == t:
                        pending[last] += vol
                slots = 0 if t == lost else 256
                if t%2 == 0:
                    slots += fixed[t//2-1]
                    if lost in (t-1, t):
                        slots += p
                for last in sorted(pending):
                    used = min(slots, pending[last])
                    slots -= used
                    pending[last] -= used
                assert pending[t] == 0
            assert sum(pending.values()) == 0
    assert min(costs) == 896
    assert [p for p,cost in enumerate(costs) if cost==896] == [128]
    print("225 pool sizes x 9 calendars. Minimum at 5/2 is 448 units at pool 128")


if __name__ == "__main__":
    reserve_mix()
    all_checks()
    rank_suite()
