# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Sharp ratio for equally weighted common cutoffs on anonymous score chains."""
from fractions import Fraction
import json
from math import lcm

from certificate import shortest
from energy import transitions
from flow import bounds


def dimensions(m):
    """The LCM grows quickly. Inspect the dimensions before constructing large examples."""
    if type(m) is not int or m < 1:
        raise ValueError("Expected a positive integer cutoff count")
    gates = lcm(*range(1, m+1))
    ceiling_sum = sum(gates // s for s in range(1, m+1))
    n = (m+1)*gates - ceiling_sum
    return dict(m=m, gates=gates, items=n, layers=4*gates, sum_independent=ceiling_sum,
                ratio=str(Fraction(gates, ceiling_sum)))


def roster(m):
    """Materialize the finite construction, intended for small m."""
    total = dimensions(m)["gates"]
    before, after, gate = m+1, m+2, m+3
    rows = []
    for i in range(1, total+1):
        a = min(m, total // i)
        b = min(m, total // (total+1-i))
        rows.append([before]*(4*(i-1)) + [a, gate, gate, b] + [after]*(4*(total-i)))
    code = gate
    for s in range(2, m+1):
        jump = total // s
        for i in range(1, total-jump+1):
            j = i+jump
            code += 1
            bridge = [0]*(4*total)
            bridge[4*i-2] = gate
            bridge[4*i-1] = s
            bridge[4*i:4*j-3] = [code]*(4*jump-3)
            bridge[4*j-3] = gate
            rows.append(bridge)
    return rows


def certificate(m):
    """Place a unit price on the middle gate in every four-column block."""
    rows = roster(m)
    tables = transitions(rows)
    prices = [[int(j % 4 == 1 and x == y == m+3) for x, y, n in table]
              for j, table in enumerate(tables)]
    return dict(tables=tables, paths=rows, prices=prices, scale=1)


def check_m(m):
    """Verify using integer path prices, a complete roster and separate max flows."""
    out = dimensions(m)
    c = certificate(m)
    tables, prices, rows = c["tables"], c["prices"], c["paths"]
    if len(rows) != out["items"] or any(len(r) != out["layers"] for r in rows):
        raise AssertionError("Unexpected roster size")
    total = out["gates"]
    cost = sum(n * fee for table, fees in zip(tables, prices, strict=True)
               for (x, y, n), fee in zip(table, fees, strict=True))
    achieved = sum(min(r) for r in rows)
    # The cutoff m+1 suffices for the entire zero-survival tail.
    distances = [shortest(tables, prices, t) for t in range(1, m+2)]
    if distances != [*range(1, m+1), None] or achieved != cost or cost != total:
        raise AssertionError("Invalid path prices or common objective")
    upper = [bounds(tables, t)[1] for t in range(1, m+1)]
    if upper != [total//t for t in range(1, m+1)] or sum(upper) != out["sum_independent"]:
        raise AssertionError("Unexpected pointwise maxima")
    return dict(**out, independent_maxima=upper, achieved=achieved, price_bound=cost,
                shortest_costs_through_m_plus_one=distances)


if __name__ == "__main__":
    print(json.dumps([check_m(m) for m in range(1, 6)], indent=2))
