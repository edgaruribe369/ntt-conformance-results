# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""At most five occupied scores per version, with an exact unit-price bound."""
from fractions import Fraction
import json

from certificate import verify
from energy import transitions


def roster(d):
    """Return the complete generating roster. No hidden labels are used in the tables."""
    if type(d) is not int or d < 0:
        raise ValueError("Expected a nonnegative integer depth")
    m = 1 << d
    before, after, gate = m+1, m+2, m+3
    rows = []
    for i in range(1, m+1):
        entry = (i-1) & -(i-1) if i > 1 else m
        exit_score = i & -i
        block = [entry, gate, gate, exit_score]
        rows.append([before] * (4*(i-1)) + block + [after] * (4*(m-i)))
    for i in range(1, m):
        row = [0] * (4*m)
        row[4*i-2:4*i+2] = [gate] * 4
        rows.append(row)
    return rows


def certificate(d):
    rows = roster(d)
    gate = (1 << d)+3
    tables = transitions(rows)
    # Only the middle edge inside each block has a positive price.
    prices = [[int(j % 4 == 1 and x == y == gate) for x, y, n in table]
              for j, table in enumerate(tables)]
    return dict(tables=tables, paths=rows, prices=prices, scale=1)


def check_depth(d):
    c = certificate(d)
    m = 1 << d
    result = verify(c)  # Integer path-price check and flow.bounds at every cutoff.
    widths = [len(set(col)) for col in zip(*c["paths"])]
    levels = {x for row in c["paths"] for x in row}
    if max(widths) > 5 or len(levels) > d+5:
        raise AssertionError("Score alphabet exceeded")
    for cutoff, low, high in result["ranges"]:
        expected = m // (1 << (cutoff-1).bit_length())
        if high != expected:
            raise AssertionError((d, cutoff, high, expected))
    if (not result["exact"] or result["attainable"] != m
            or 2*result["pointwise"] != m*(d+2)):
        raise AssertionError("Inconsistent sum")
    return dict(depth=d, m=m, items=result["n"], layers=len(widths),
                max_width=max(widths), alphabet=len(levels),
                sum_independent=result["pointwise"], achieved=result["attainable"],
                price_bound=result["ceiling"],
                ratio=str(Fraction(result["attainable"], result["pointwise"])))


if __name__ == "__main__":
    print(json.dumps([check_depth(d) for d in range(6)], indent=2))
