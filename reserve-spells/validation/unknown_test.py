# SPDX-License-Identifier: MIT
"""Exhaustive subset selection and direct deletion by blackout starting time."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from random import Random
import sys


def evaluate(module, records, H, W, b, deadlines, counts):
    starts = {t for _, _, t in records}
    masks = set()
    for s in starts | {max(starts,default=0)+1}:
        survived = [i for i, (_, _, t) in enumerate(records) if not s <= t < s+W]
        for j in range(min(b,len(survived))+1):
            for extra in combinations(survived,j):
                masks.add(sum(1<<i for i in survived if i not in extra))
    def gap(m):
        previous = result = 0
        for i,(l,r,_) in enumerate(records):
            if m & (1<<i):
                result = max(result,l-previous)
                previous = max(previous,r)
        return max(result,H-previous)
    states = range(1<<len(records))
    raw = [gap(s) for s in states]
    risks = [max(raw[m&s] for m in masks) for s in states]
    case = records,H,W,b
    assert module.worst(records,H,W,b)==risks[-1],case
    counts["cases"] += 1
    counts["subsets"] += len(states)
    counts["subset-pattern pairs"] += len(states)*len(masks)
    for d in set(deadlines) | {max(0,risks[-1]-1),risks[-1]}:
        best = min((s.bit_count() for s in states if risks[s]<=d),default=None)
        output = module.solve(records,H,d,W,b)
        if best is None:
            assert output is None,(case,d,output,best)
            counts["infeasible"] += 1
        else:
            assert output is not None and len(output)==len(set(output))==best,(case,d,output,best)
            assert all(type(i) is int and 0<=i<len(records) for i in output)
            chosen = sum(1<<i for i in output)
            assert risks[chosen]<=d,(case,d,output,best)
            assert module.worst([records[i] for i in sorted(output)],H,W,b)==risks[chosen]
            counts["feasible"] += 1


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
    import drifting
    counts = Counter()
    for n in range(4):
        ordered = list(combinations_with_replacement(range(3),n))
        for left,right,times in product(ordered,repeat=3):
            if any(l>r for l,r in zip(left,right)):
                continue
            for W,b in product((1,2,3),range(3)):
                evaluate(drifting,list(zip(left,right,times)),2,W,b,range(3),counts)
    print("Movable grid",dict(counts),flush=True)
    counts = Counter()
    rng = Random(99877)
    for _ in range(800):
        H = rng.choice((0,5,18,70,10**20))
        W = rng.choice((1,2,5,8,15))
        n = rng.randrange(4,10)
        left = sorted(rng.randint(0,H) for _ in range(n))
        right = sorted(rng.randint(l,H) for l in left)
        t = sorted(rng.randint(-6,12) for _ in range(n))
        evaluate(drifting,list(zip(left,right,t)),H,W,rng.randrange(4),
                 (0,H,rng.randint(0,H),H+1),counts)
    print("Movable seeded",dict(counts))


if __name__=="__main__":
    main()
