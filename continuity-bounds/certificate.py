# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independently check integer path rosters and dual bounds. Standard library only."""
from collections import Counter
import json
from pathlib import Path
from flow import bounds, lower_witness
from energy import transitions


def require(ok, message):
    if not ok:
        raise ValueError(message)


def shortest(tables, prices, cutoff):
    # Minimum integer price of an eligible path, or None if no such path exists.
    cost = {a:0 for a,_,_ in tables[0] if a >= cutoff}
    for table, fees in zip(tables, prices, strict=True):
        after = {}
        for (a,b,_),fee in zip(table, fees, strict=True):
            if a in cost and b >= cutoff:
                new = cost[a] + fee
                after[b] = min(after.get(b,new),new)
        cost = after
    return min(cost.values(), default=None)


def verify(c):
    tables, prices, scale = c["tables"], c["prices"], c["scale"]
    require(type(scale) is int and scale > 0, "Denominator")
    require(all(type(f) is int and f>=0 for row in prices for f in row), "Prices")
    levels = sorted(set(x for row in tables for a,b,_ in row for x in (a,b)))
    require(levels and min(levels)>=0, "Nonnegative scores")
    paths = c["paths"]
    require(all(len(path)==len(tables)+1 and all(type(x) is int for x in path)
                for path in paths), "Roster dimensions")
    require(transitions(paths) == tables, "Primal flow differs from reported margins")
    realized = sum(min(p) for p in paths)
    cost = sum(fee*q for table, fees in zip(tables, prices, strict=True)
               for (_,_,q),fee in zip(table, fees, strict=True))
    for t in levels:
        distance = shortest(tables, prices, t)
        require(distance is None or distance >= t*scale, "Price certificate")
    require(realized <= cost//scale, "Inconsistent price bound")
    low = lower_witness(tables)
    require(transitions([path for path,q in low for _ in range(q)])==tables, "Lower table")
    ranges = []
    for t in range(1,max(levels)+1):
        l,u = bounds(tables,t)
        require(sum(q for path,q in low if min(path)>=t)==l, "Lower mismatch")
        ranges.append([t,l,u])
    return dict(n=len(paths), minimum=sum(r[1] for r in ranges),
                attainable=realized, ceiling=cost//scale, pointwise=sum(r[2] for r in ranges),
                exact=realized==cost//scale, ranges=ranges)


if __name__ == "__main__":
    for p in sorted(Path(__file__).parent.glob("certificate-*.json")):
        result = verify(json.loads(p.read_bytes()))
        print(p.name, {k:v for k,v in result.items() if k!="ranges"})
