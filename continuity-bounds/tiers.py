# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Check the complete efficient frontier for 19% and 20% on the Monday tables."""
from pathlib import Path
import argparse
import json
from certificate import require, shortest
from energy import transitions
from flow import bounds

HERE = Path(__file__).parent


def verify_tiers(tables, c):
    scale, prices = c["scale"], c["prices"]
    require(type(scale) is int and scale > 0, "Invalid price scale")
    require(all(type(v) is int and v >= 0 for row in prices for v in row), "Invalid price")
    upper = [bounds(tables, t)[1] for t in (19,20)]
    require(upper == [70,60], "Separate optima")
    cost = sum(fee*q for table, row in zip(tables, prices, strict=True)
               for (_,_,q),fee in zip(table, row, strict=True))
    for t in (19,20):
        distance = shortest(tables,prices,t)
        require(distance is not None and distance >= (t-18)*scale, "Insufficient path cost")
    ceiling = cost//scale
    require(ceiling == 127, "Joint bound")
    found = set()
    for paths in c["rosters"]:
        require(all(len(p)==len(tables)+1 and all(type(x) is int for x in p)
                    for p in paths), "Roster shape")
        require(transitions(paths)==tables, "Changed pair counts")
        answers = tuple(sum(min(p)>=t for p in paths) for t in (19,20))
        require(sum(answers)==ceiling, "Off the frontier")
        found.add(answers)
    require(found == {(k,ceiling-k) for k in range(ceiling-upper[1],upper[0]+1)},
            "Missing attainable maximum")
    return sorted(found)


def generate(tables):
    from fit import pack
    fees = pack(tables, targets=())
    rosters = [pack(tables, targets=(k,127-k)) for k in range(67,71)]
    return dict(prices=fees["prices"], scale=fees["scale"], rosters=rosters)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--generate",type=Path,help="Write a new verified certificate here")
    args = parser.parse_args()
    tables = json.loads((HERE/"certificate-1.json").read_bytes())["tables"]
    obj = generate(tables) if args.generate else json.loads((HERE/"tiers.json").read_bytes())
    print(verify_tiers(tables,obj))
    if args.generate:
        args.generate.write_text(json.dumps(obj,separators=(",",":"))+"\n")
