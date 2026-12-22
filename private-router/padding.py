# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Finite check of a single-record, length-only privacy calculation.

No encryption occurs here. Only probabilities over integer byte counts are used.
"""
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path

GRID = 8


def compositions(n, k):
    if k == 1:
        yield (n,)
    else:
        for x in range(n+1):
            for tail in compositions(n-x, k-1):
                yield (x,) + tail


def check():
    observed = json.loads(Path(__file__).with_name("study.json").read_text())
    sizes = sorted({e["payload"] for e in observed["fixtures"]["examples"]})
    if sizes != [128, 160, 208]:
        raise ValueError("unexpected length support")
    laws = [[(0,)*i+v for v in compositions(GRID, len(sizes)-i)] for i in range(len(sizes))]
    cases = list(product(*laws))
    records = []
    for units in range(GRID+1):
        def allowed(p):
            return all(sum(abs(a-b) for a, b in zip(x, y)) <= 2*units
                       for x, y in combinations(p, 2))
        def costs(p):
            return tuple(sum(s*x for s, x in zip(sizes, law)) for law in p)
        optimum = [(GRID-units)*sizes[-1]+units*s for s in sizes]
        feasible = [costs(p) for p in cases if allowed(p)]
        if tuple(optimum) not in feasible or [min(col) for col in zip(*feasible)] != optimum:
            raise ArithmeticError("predicted minimum does not agree with enumeration")
        records.append(dict(delta=str(Fraction(units, GRID)), feasible=len(feasible),
                            expected_payloads=[str(Fraction(v, GRID)) for v in optimum]))
    return dict(payload_sizes=sizes, laws_per_budget=len(cases), budgets=records,
                repeated_tv=str(1-Fraction(7, 8)**8))


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
