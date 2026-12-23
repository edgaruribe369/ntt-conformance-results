# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Stopping certificates for finite, weighted tool checklists with shared checks.

Each dictionary maps a bitmask of required Boolean tools to its integer weight.
Mask zero denotes a resolved vote. Ties favor the first answer. Unqueried tools
are allowed all binary completions. This module is for small checklist models.
"""
from collections import defaultdict, deque
from itertools import combinations


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit
        mask ^= bit


def subsets(mask):
    sub = mask
    while sub:
        yield sub
        sub = (sub-1) & mask
    yield 0


def restrict(terms, tested, passed):
    """Remove failed traces and collapse already-passed prerequisites."""
    out = defaultdict(int)
    for t, mass in terms.items():
        if not t & tested & ~passed:
            out[t & ~tested] += mass
    return dict(out)


def uncancelled(a, b):
    return {x:y-b.get(x, 0) for x, y in a.items() if y > b.get(x, 0)}


def score(terms, passed):
    return sum(v for t, v in terms.items() if not t & ~passed)


def deficit(a, b):
    """Unmatched rival weight by integral maximum flow, no constant terms."""
    if not a or not b:
        return sum(b.values())
    keys = list(a)
    left = len(b)
    sink = left + len(a) + 1
    edges = [[] for _ in range(sink+1)]
    def add(u, v, w):
        f = [v, w, None]
        r = [u, 0, f]
        f[2] = r
        edges[u].append(f)
        edges[v].append(r)
    goal = sum(b.values())
    for u, (t, w) in enumerate(b.items(), 1):
        add(0, u, w)
        for v, s in enumerate(keys, left+1):
            if not s & ~t:
                add(u, v, goal)
    for v, s in enumerate(keys, left+1):
        add(v, sink, a[s])
    level, cursor = [], []
    def send(u, limit):
        if u == sink:
            return limit
        while cursor[u] < len(edges[u]):
            e = edges[u][cursor[u]]
            if e[1] and level[e[0]] == level[u]+1:
                amt = send(e[0], min(e[1], limit))
                if amt:
                    e[1] -= amt
                    e[2][1] += amt
                    return amt
            cursor[u] += 1
        return 0
    while goal:
        level = [-1]*(sink+1)
        level[0] = 0
        queue = deque([0])
        while queue:
            u = queue.popleft()
            for v, w, _ in edges[u]:
                if w and level[v] == -1:
                    level[v] = level[u]+1
                    queue.append(v)
        if level[sink] < 0:
            break
        cursor = [0]*(sink+1)
        while goal:
            delta = send(0, goal)
            if not delta:
                break
            goal -= delta
    return goal


def neighborhoods(a, b):
    return {i: {u for u in b if i & u} for t in a for i in bits(t)}


def exact_for_all_weights(a, b):
    n = neighborhoods(a, b)
    return all(any(all(n[i] <= n[j] for j in bits(t)) for i in bits(t))
               for t in a if t)


def conflicts(a,b):
    n = neighborhoods(a,b)
    return {i|j for t in a for i,j in combinations(bits(t), 2)
            if not (n[i] <= n[j] or n[j] <= n[i])}


def cover(edges):
    """A minimum-cardinality cover by branching over one edge."""
    if not edges:
        return 0
    return min((i | cover({e for e in edges if not i & e})
                for i in bits(min(edges))), key=int.bit_count)


def bound(a, b, method="flow"):
    """Upper bound on the rival's lead. Includes all constant terms."""
    a,b = dict(a),dict(b)
    offset = b.pop(0,0)-a.pop(0,0)
    if method=="interval":
        return offset+sum(b.values())
    a,b = uncancelled(a,b),uncancelled(b,a)
    if method=="cancel":
        return offset+sum(b.values())
    if method=="flow":
        return offset+deficit(a,b)
    if method=="branch":
        c = cover(conflicts(a,b))
        return offset+max(bound(restrict(a,c,x),restrict(b,c,x),"flow") for x in subsets(c))
    if method=="literal":
        full = 0
        for t in list(a)+list(b):
            full |= t
        return offset+max(score(b,x)-score(a,x) for x in subsets(full))
    raise ValueError(method)


def choose(votes):
    return max(range(len(votes)), key=votes.__getitem__)


def forced(terms, method="flow"):
    """Return a certified answer index or None. No access to hidden data."""
    winner = choose([a.get(0,0) for a in terms])
    if choose([sum(a.values()) for a in terms]) != winner:
        return None
    for j, rival in enumerate(terms):
        if j != winner and bound(terms[winner], rival, method) > -int(winner > j):
            return None
    return winner


def run(terms, tool, order, method="flow"):
    """The same order is used by all methods. A tool is never charged twice."""
    count = tested = passed = 0
    while True:
        rem = [restrict(a, tested, passed) for a in terms]
        out = forced(rem, method)
        if out is not None:
            return out, count
        live = 0
        for a in rem:
            for t in a:
                live |= t
        i = next(i for i in order if i & live)
        if tool(i):
            passed |= i
        tested |= i
        count += 1
