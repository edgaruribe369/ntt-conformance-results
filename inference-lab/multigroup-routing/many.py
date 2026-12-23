# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Three-request controller for any positive number of private groups.

1 means a short execution. The caller supplies three independent references
per group, fresh for the block, and three independent live decisions. Only
the released bits are visible in this statistical model.
"""
from collections import deque
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, lcm, prod
from numbers import Integral
from random import SystemRandom

PROFILES = {'first': (55, 9, 54), 'second': (56, 2, 54)}


def summary(weak):
    """Canonical tuple of totals below three. A zero forces zero output."""
    if 0 in weak:
        return (0,)
    if len(weak) >= 3:
        return (1, 1, 1) if 1 in weak else (2, 2, 2)
    return tuple(sorted(weak))


def law(state, profile):
    """Distribution of the number of short releases on a virtual state."""
    if state == (0,):
        return (1, 0, 0, 0)
    if len(state) == 3:
        x, y, z = PROFILES[profile]
        if state[0] == 1:
            return (F(64-x, 64), F(x, 64), 0, 0)
        return (F(64-y-z, 64), F(y, 64), F(z, 64), 0)
    if state == (1, 1):
        return (F(2, 9), F(7, 9), 0, 0)
    if state == (2, 2):
        return (F(2, 36), F(9, 36), F(25, 36), 0)
    return tuple(int(k == min(state, default=3)) for k in range(4))


def expected(rates, profile='first'):
    """Expected TOTAL short releases. Fraction inputs give exact arithmetic."""
    if profile not in PROFILES:
        raise ValueError("unknown profile")
    probs = {(): 1}
    count = 0
    for p in rates:
        if not 0 <= p <= 1:
            raise ValueError("probability out of range")
        count += 1
        update = {}
        for i in range(4):
            w = comb(3, i)*p**i*(1-p)**(3-i)
            for key, v in probs.items():
                out = key if i == 3 else summary(key + (i,))
                update[out] = update.get(out, 0)+w*v
        probs = update
    if not count:
        raise ValueError("at least one group required")
    return sum(v*sum(k*w for k, w in enumerate(law(state, profile)))
               for state, v in probs.items())


def hyper(n, total, size, i):
    """Mass at i successes in a uniform sample without replacement."""
    if i > total or size-i > n-total:
        return F(0)
    return F(comb(total, i)*comb(n-total, size-i), comb(n, size))


def measures(active, totals, inactive, profile):
    """Conditional input and target laws for one compressed state."""
    grid = list(product(*(range(a+1) for a in active)))
    src = {r: prod(hyper(3+a, n, a, x) for a, n, x in zip(active, totals, r))
           for r in grid}
    mix = [F(0)]*4
    for virtual in product(range(4), repeat=len(active)):
        weight = prod(hyper(3+a, n, 3, x) for a, n, x in zip(active, totals, virtual))
        if weight:
            key = summary(inactive + tuple(x for x in virtual if x < 3))
            for i, v in enumerate(law(key, profile)):
                mix[i] += v*weight
    dst = {r: mix[sum(r)]*prod(comb(a, x) for a, x in zip(active, r))/comb(3, sum(r))
           for r in grid}
    if sum(src.values()) != 1 or sum(dst.values()) != 1:
        raise ArithmeticError('conditional law')
    return src, dst


@lru_cache(maxsize=1440)
def plan(active, totals, inactive, profile):
    """Exact transport probabilities by live count. States with zeros exit early."""
    src, dst = measures(active, totals, inactive, profile)
    return transport(src,dst)


def transport(src,dst):
    residual = {}
    def edge(i, j, weight):
        residual.setdefault(i, {})[j] = weight
        residual.setdefault(j, {})[i] = F(0)
    for r in src:
        edge('in', ('x', r), src[r])
    for s in dst:
        edge(('y', s), 'out', dst[s])
    for r, s in product(src, dst):
        if all(i >= j for i, j in zip(r, s)):
            edge(('x', r), ('y', s), F(1))
    while True:
        seen = {'in': None}
        queue = deque(['in'])
        while queue and 'out' not in seen:
            i = queue.popleft()
            for j, v in residual[i].items():
                if v and j not in seen:
                    seen[j] = i
                    queue.append(j)
        if 'out' not in seen:
            break
        path = []
        j = 'out'
        while j != 'in':
            path.append((seen[j], j))
            j = seen[j]
        value = min(residual[i][j] for i, j in path)
        for i, j in path:
            residual[i][j] -= value
            residual[j][i] += value
    if any(residual['in'].values()):
        raise ArithmeticError('no feasible transport')
    rows = {}
    for r in src:
        if not src[r]:
            continue
        rows[r] = {s: residual[('y', s)].get(('x', r), F(0))/src[r] for s in dst}
        if min(rows[r].values()) < 0 or sum(rows[r].values()) != 1:
            raise ArithmeticError('conditional row')
    for s in dst:
        if sum(src[r]*rows[r][s] for r in rows) != dst[s]:
            raise ArithmeticError('conditional output')
    return rows


def release(labels, live, refs, rng=None, profile='first'):
    """Labels are zero-based integers. Use fresh private randomness in the
    model. Supplying a seeded generator is for repeatable simulations.
    """
    if profile not in PROFILES:
        raise ValueError("unknown profile")
    if len(labels) != 3 or any(not isinstance(g, Integral) or not 0 <= g < len(refs)
                               for g in labels):
        raise ValueError("three valid group indices required")
    for row in (live, *refs):
        if len(row) != 3 or not all(isinstance(x, Integral) and x in (0, 1) for x in row):
            raise ValueError("live and each group require three binary observations")
    labels = tuple(map(int, labels))
    groups = sorted(set(labels), key=lambda g: (-labels.count(g), g))
    active = tuple(labels.count(g) for g in groups)
    slots = [[i for i in range(3) if labels[i] == g and live[i]] for g in groups]
    r = tuple(map(len, slots))
    refsum = [sum(map(int, values)) for values in refs]
    totals = tuple(refsum[g]+i for g, i in zip(groups, r))
    inactive = summary(tuple(n for g, n in enumerate(refsum) if g not in groups and n < 3))
    if 0 in totals or inactive == (0,):
        return (0, 0, 0)
    row = plan(active, totals, inactive, profile)[r]
    if rng is None:
        rng = SystemRandom()
    den = lcm(*(w.denominator for w in row.values()))
    draw = rng.randrange(den)
    for s, w in row.items():
        draw -= int(den*w)
        if draw < 0:
            out = [0, 0, 0]
            for positions, k in zip(slots, s):
                for i in rng.sample(positions, k):
                    out[i] = 1
            return tuple(out)
    raise ArithmeticError('conditional sampling')
