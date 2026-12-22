# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Least-cost robust row precision for a fixed top-k linear router.

All inputs are exact multiples of 2^-20. All comparisons use integer arithmetic.
The synthetic examples contain no external data. Run with Python 3.10+.
"""
from functools import lru_cache
from itertools import product
import json
import random

BITS = (4, 8, 16)
S = 1 << 20


def example(index=0):
    """Three fixed synthetic 8-by-32 routers, each selecting three experts."""
    specs = (
        ((0, 1, 2), (1, 52, 210), (1, 25, 100, 180, 240)),
        ((2, 4, 7), (5, 30, 200), (9, 15, 140, 200, 280)),
        ((1, 3, 6), (1, 9, 27), (1, 2, 10, 150, 180)),
    )
    if type(index) is not int or not 0 <= index < len(specs):
        raise ValueError("expected example index 0, 1 or 2")
    selected, above, below = specs[index]
    rng = random.Random(23731 + index)
    # Signed nonzero activations. The first weight sets the nominal score.
    center = [8] + [rng.choice((-1, 1)) for _ in range(31)]
    radius = 32
    box = [((v*S//8 - radius)/S, (v*S//8 + radius)/S) for v in center]
    pos, neg = iter(above), iter(below)
    weights = []
    for i in range(8):
        score = (next(pos) if i in selected else -next(neg))*1024
        tail = [8*rng.randint(-32768, 32768) for _ in range(31)]
        first = score - sum(v*w for v, w in zip(center[1:], tail))//8
        weights.append([x/S for x in [first, *tail]])
    return dict(weights=weights, box=box, selected=list(selected))


def _units(x):
    if type(x) not in (int, float) or not -1e6 <= x <= 1e6 or int(x*S) != x*S:
        raise ValueError("input outside supported 2^-20 fixed-point grid")
    return int(x*S)


def _code(w, b):
    step = S >> (b-1)
    n, rem = divmod(w, step)
    n += int(2*rem > step or (2*rem == step and n % 2))
    if not -(1 << (b-1)) <= n < (1 << (b-1)):
        raise ValueError("weight outside supported signed fixed-point range")
    return n


def _quant(w, b):
    return _code(w, b)*(S >> (b-1))


def _hull(w, b):
    values = [w] + [_quant(w, d) for d in BITS if d >= b]
    return min(values), max(values)


def _product(lo, hi, x, y):
    return min(lo*x, lo*y, hi*x, hi*y)


def _margin(left, right, box):
    return sum(_product(l-v, u-r, x, y)
               for (l, u), (r, v), (x, y) in zip(left, right, box))


def _tables(case):
    return _build(tuple(map(tuple, case["weights"])), tuple(map(tuple, case["box"])),
                  tuple(case["selected"]))


@lru_cache(maxsize=8)
def _build(weights, box, selected):
    n, d = len(weights), len(box)
    if not d or d % 2 or any(len(row) != d for row in weights):
        raise ValueError("require even nonzero dimension and rectangular rows")
    if (not 0 < len(selected) < n or len(set(selected)) != len(selected)
            or any(type(i) is not int or not 0 <= i < n for i in selected)):
        raise ValueError("invalid selected set")
    box = [(_units(x), _units(y)) for x, y in box]
    if any(x > y for x, y in box):
        raise ValueError("invalid activation interval")
    weights = [[_units(w) for w in row] for row in weights]
    cells = {(i, b): [_hull(w, b) for w in row]
             for i, row in enumerate(weights) for b in BITS}
    point = {(i, b): [(_quant(w, b),)*2 for w in row]
             for i, row in enumerate(weights) for b in BITS}
    robust, direct = {}, {}
    for i in selected:
        for j in range(n):
            if j in selected:
                continue
            for lookup, table in ((cells, robust), (point, direct)):
                table[i, j] = {(b, c): _margin(lookup[i, b], lookup[j, c], box)
                               for b in BITS for c in BITS}
    return n, d, selected, robust, direct


def _validate(bits, n):
    if len(bits) != n or any(type(b) is not int or b not in BITS for b in bits):
        raise ValueError("need one width from 4, 8, 16 for each row")


def _passes(table, bits):
    return all(m[bits[i], bits[j]] > 0 for (i, j), m in table.items())


def feasible(case, bits):
    """True iff all selected rows strictly beat every excluded row on the hull."""
    n, _, _, table, _ = _tables(case)
    _validate(bits, n)
    return _passes(table, bits)


def pack(case, bits):
    """Row-major signed Q1.(b-1). Big endian, high nibble first, no metadata."""
    n, d, _, _, _ = _tables(case)
    _validate(bits, n)
    payload = bytearray()
    for row, b in zip(case["weights"], bits):
        v = 0
        for w in row:
            v = (v << b) | (_code(_units(w), b) % (1 << b))
        payload.extend(v.to_bytes(d*b//8, "big"))
    return bytes(payload)


def _cut(n, d, selected, table):
    # ID 0 = source, 1 = sink. Threshold nodes mean "more than b bits".
    # Winners pay on sink side. Losers pay on source side.
    size = 2 + 2*n
    r = [[0]*size for _ in range(size)]
    huge = 1 + n*d*(BITS[-1] - BITS[0])//8

    def node(i, b):
        if b == BITS[-1]:
            return 0 if i in selected else 1  # cannot upgrade beyond 16 bits
        return 2 + 2*i + BITS.index(b)

    for i in range(n):
        a, b = node(i, 4), node(i, 8)
        for u, v, cost in ((0, a, d//2), (0, b, d), (a, b, huge)):
            if i in selected:
                r[u][v] += cost
            else:
                # Reverse the implication and replace source by sink.
                r[v][1 if u == 0 else u] += cost
    for (i, j), margins in table.items():
        for (b, c), margin in margins.items():
            if margin <= 0:
                r[node(i, b)][node(j, c)] += huge

    # Edmonds-Karp with exact integer capacities in bytes.
    flow = 0
    while True:
        parent = {0: None}
        queue = [0]
        for u in queue:
            for v, cap in enumerate(r[u]):
                if cap and v not in parent:
                    parent[v] = u
                    queue.append(v)
        if 1 not in parent:
            break
        v, amount = 1, huge
        while v:
            u = parent[v]
            amount = min(amount, r[u][v])
            v = u
        v = 1
        while v:
            u = parent[v]
            r[u][v] -= amount
            r[v][u] += amount
            v = u
        flow += amount
        if flow >= huge:
            raise ValueError("no feasible precision assignment")

    bits = [BITS[sum((node(i, b) in parent) != (i in selected) for b in BITS[:-1])]
            for i in range(n)]
    if not _passes(table, bits) or sum(bits)*d//8 != flow + n*d//2:
        raise ArithmeticError("residual cut and assignment disagree")
    return bits


def _greedy(n, table):
    """Try descending each row from every feasible uniform start in both orders."""
    best = None
    for b in BITS:
        if not _passes(table, [b]*n):
            continue
        for order in (range(n), reversed(range(n))):
            bits = [b]*n
            for i in order:
                for candidate in BITS:
                    bits[i] = candidate
                    if _passes(table, bits):
                        break
            best = min(best or sum(bits), sum(bits))
    return best


def solve(case):
    """Cut solver plus optional independent small-case enumeration for comparison."""
    n, d, selected, table, direct = _tables(case)
    bits = _cut(n, d, selected, table)
    margin = min(m[bits[i], bits[j]] for (i, j), m in table.items())
    uniform = min(b for b in BITS if _passes(table, [b]*n))
    report = dict(bits=bits, bytes=d*sum(bits)//8, minimum_margin=margin/(S*S),
                  uniform_bytes=n*d*uniform//8, greedy_bytes=d*_greedy(n, table)//8,
                  optimality_checked=False)
    if n <= 9:
        exhaustive = min(sum(b) for b in product(BITS, repeat=n) if _passes(table, b))
        if exhaustive != sum(bits):
            raise ArithmeticError("exhaustive comparison failed")
        fixed = min(sum(b) for b in product(BITS, repeat=n) if _passes(direct, b))
        report.update(optimality_checked=True, fixed_only_bytes=d*fixed//8)
    return report


if __name__ == "__main__":
    print(json.dumps([solve(example(i)) for i in range(3)], indent=2))
