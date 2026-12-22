# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Precision certificates for whole rows. Python 3.10+. No trained weights."""
from itertools import product
import json
from random import Random
from statistics import median

import router as r


def menu(case):
    """Minimum over shared activations and independent whole-row upgrades.

    Value 32 is a sentinel for the exact reference, not a fourth packed width.
    Validation and fixed-point conventions are shared with the hull baseline.
    """
    n, d, selected, hull, direct = r._tables(case)
    box = [(r._units(x), r._units(y)) for x, y in case["box"]]
    levels = r.BITS + (32,)
    reference = [[r._units(w) for w in row] for row in case["weights"]]
    rows = {(i, b): tuple(w if b == 32 else r._quant(w, b) for w in row)
            for i, row in enumerate(reference) for b in levels}
    tables = {}
    for i, j in hull:
        def pair(b, c):
            return sum(min((u-v)*x, (u-v)*y)
                       for u, v, (x, y) in zip(rows[i, b], rows[j, c], box))
        raw = {(b, c): pair(b, c) for b in levels for c in levels}
        table = {(b, c): min(value for (s, t), value in raw.items() if s >= b and t >= c)
                 for b in r.BITS for c in r.BITS}
        for key, val in table.items():
            if not hull[i, j][key] <= val <= direct[i, j][key]:
                raise ArithmeticError("margin nesting failed")
        tables[i, j] = table
    return tables


def cost(case, bits):
    return len(case["box"])*sum(bits)//8


def analyze(case, table, exhaustive=True):
    n, d, selected, _, _ = r._tables(case)
    bits = r._cut(n, d, selected, table)
    report = dict(bits=bits, payload=cost(case, bits),
                  uniform=next(cost(case, [b]*n) for b in r.BITS if r._passes(table, [b]*n)),
                  greedy=r._greedy(n, table)*d//8,
                  margin_numerator=min(t[bits[i], bits[j]] for (i, j), t in table.items()))
    if exhaustive:
        if n > 9:
            raise ValueError("exhaustive oracle limited to nine rows")
        ref = min(sum(v) for v in product(r.BITS, repeat=n) if r._passes(table, v))
        if ref != sum(bits):
            raise ArithmeticError("exhaustive optimum disagrees")
    return report


def generate(seed, n=8, d=32, k=3):
    """Independent of the three fixtures. Scores are constructed around a split."""
    rng = Random(seed)
    s = r.S
    selected = sorted(rng.sample(range(n), k))
    directions = [rng.choice((-1, 1)) for _ in range(d-1)]
    radius = rng.choice([8, 32, 128, 512])
    box = [((u-radius)/s, (u+radius)/s) for u in [s]+[v*s//8 for v in directions]]
    weights = []
    for i in range(n):
        gap = rng.choice([1, 2, 4, 8, 16, 32, 64, 128, 256])
        target = (1 if i in selected else -1)*gap*1024
        tail = [8*rng.randint(-16384, 16384) for _ in directions]
        first = target - sum(v*w for v, w in zip(directions, tail))//8
        weights.append([w/s for w in [first, *tail]])
    return dict(weights=weights, box=box, selected=selected)


def fixture_study():
    cases = [r.example(t) for t in range(3)]
    tables = [menu(c) for c in cases]
    summaries = []
    for c, table in zip(cases, tables):
        hull, match = r.solve(c), analyze(c, table)
        summaries.append(dict(hull=hull["bytes"], fixed=hull["fixed_only_bytes"], **match))
    joint = min((sum(v)*4, v) for v in product(r.BITS, repeat=8)
                if all(r._passes(t, v) for t in tables))
    return dict(examples=summaries, shared_bits=joint[1], shared_cost=joint[0],
                shared_length=max(row["payload"] for row in summaries))


def sweep():
    rows = []
    for seed in range(31000, 31100):
        c = generate(seed)
        hull, direct = r._tables(c)[3:]
        t = menu(c)
        row = dict(seed=seed)
        for kind, table in (("menu", t), ("hull", hull)):
            if r._passes(table, [16]*8):
                a = analyze(c, table)
                row[kind] = a["payload"]
                if kind == "menu":
                    row.update(greedy=a["greedy"], uniform=a["uniform"])
            else:
                if any(r._passes(table, v) for v in product(r.BITS, repeat=8)):
                    raise ArithmeticError("infeasibility check failed")
                row[kind] = None
        row["fixed"] = min((sum(v)*4 for v in product(r.BITS, repeat=8)
                            if r._passes(direct, v)), default=None)
        rows.append(row)
    ok = [row for row in rows if row["menu"] is not None]
    paired = [row for row in ok if row["hull"] is not None]
    return dict(total=len(rows), menu_feasible=len(ok), both_feasible=len(paired),
                fixed_feasible=sum(row["fixed"] is not None for row in rows),
                menu_better_than_hull=sum(row["menu"] < row["hull"] for row in paired),
                menu_beats_greedy=sum(row["menu"] < row["greedy"] for row in ok),
                menu_beats_uniform=sum(row["menu"] < row["uniform"] for row in ok),
                medians_paired={key: median(row[key] for row in paired)
                                for key in ("fixed", "menu", "hull", "greedy", "uniform")},
                rows=rows)


if __name__ == "__main__":
    print(json.dumps(dict(fixtures=fixture_study(), sweep=sweep()), indent=2))
