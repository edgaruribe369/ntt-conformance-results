# SPDX-License-Identifier: MIT
"""Verify maximum low-stock duration with record or collection-batch erasures.
Times in all span calculations are integer multiples of 1/950 second.
Inputs are the unmodified public files from 10.5281/zenodo.15873852.
"""
from datetime import datetime
from hashlib import sha256
from itertools import combinations, groupby
from fractions import Fraction
from pathlib import Path
import json
import random
import sys

SPEED, CAP = 950, 1200000
FILES = {
    "COW": (16555,"88ed99fac6122cc52b6d35c9b91e1d73e2cc1cd9996175c80b7eb824dbfc0dac"),
    "T12": (11050,"d8befbb1f489204a870be8e8aeb8aca3203d422d0f86f0a63870c70a84e567b8")
}


def read_trace(directory, route):
    size, digest = FILES[route]
    raw = (Path(directory)/f"data_{route}.txt").read_bytes()
    assert sha256(raw).hexdigest() == digest
    ticks, stock, rate = [], [], []
    for line in raw.decode("ascii").splitlines():
        ts, number = line.split()
        t = int(datetime.fromisoformat(ts.replace("Z","+00:00")).timestamp())
        x = CAP
        if ticks:
            elapsed = t - ticks[-1]
            assert elapsed > 0
            x = max(0,min(CAP,stock[-1]+elapsed*(min(rate[-1],2*SPEED)-SPEED)))
            assert abs(x-stock[-1]) <= SPEED*elapsed
        ticks.append(t)
        stock.append(x)
        rate.append(Fraction(number)*1000//1)
    assert len(ticks) == size and 0 <= min(rate) <= max(rate) <= 2*SPEED
    return ticks, stock


def supports(ticks, stock, level, batch):
    end = SPEED*(ticks[-1]-ticks[0])
    intervals = []
    for idx,(t,x) in enumerate(zip(ticks,stock,strict=True)):
        margin = x-level
        if margin >= 0:
            center = SPEED*(t-ticks[0])
            intervals.append((max(0,center-margin),min(end,center+margin),
                              t//300 if batch else idx))
    for (a,b,k),(x,y,j) in zip(intervals,intervals[1:]):
        assert a <= x and b <= y and k <= j
    return end, intervals


def longest(end, intervals, loss):
    """Return maximal length, start, end and one subset of discarded IDs."""
    assert loss >= 0
    groups = [list(g) for _,g in groupby(intervals,lambda p:p[2])]
    count = min(loss,len(groups))
    # Gaps internal to groups do not require erasures.
    best = (0,0,0,())
    for group in groups:
        for (_,r,_),(l,_,_) in zip(group,group[1:]):
            if l-r > best[0]:
                best = (l-r,r,l,())
    # A worst new gap only needs a run of erased groups. Extending a run
    # cannot shorten a gap, so try exactly count, including horizon edges.
    for i in range(len(groups)-count+1):
        left = groups[i-1][-1][1] if i else 0
        right = groups[i+count][0][0] if i+count<len(groups) else end
        if right-left > best[0]:
            best = (right-left,left,right,tuple(g[0][2] for g in groups[i:i+count]))
    assert replay(end,intervals,best[-1]) == best[0]
    return best


def replay(end, intervals, deleted):
    active = sorted((l,r) for l,r,g in intervals if g not in deleted)
    gap = right = 0
    for a,b in active:
        gap = max(gap,a-right)
        right = max(right,b)
    return max(gap,end-right)


def small():
    rng = random.Random(42019)
    tested = 0
    for _ in range(500):
        times = [rng.randrange(300)]
        levels = [rng.randrange(500001)]
        for _ in range(rng.randrange(1,10)):
            h = rng.randrange(1,350)
            times.append(times[-1]+h)
            levels.append(max(0,levels[-1]+rng.randint(-h*SPEED,h*SPEED)))
        threshold = rng.choice(levels+[1,10000000]) or 1
        for batch in (False,True):
            end, all_rows = supports(times,levels,threshold,batch)
            labels = sorted({g for _,_,g in all_rows})
            for loss in range(4):
                direct = max(replay(end,all_rows,drop) for k in range(loss+1)
                             for drop in combinations(labels,k))
                assert longest(end,all_rows,loss)[0] == direct
                tested += 1
    return tested


def study(directory):
    output = {}
    for route in FILES:
        ts, xs = read_trace(directory,route)
        data = {"count":len(ts),"start":ts[0],"end":ts[-1],"min_stock":min(xs),
                "batches":len({t//300 for t in ts}), "scenarios":[]}
        output[route] = data
        for level in (120000,600000,960000):
            for batch in (False,True):
                end, intervals = supports(ts,xs,level,batch)
                for loss in ((1,2) if batch else (0,1,2)):
                    gap,l,r,dropped = longest(end,intervals,loss)
                    data["scenarios"].append(dict(
                        level=level, unit="batch" if batch else "individual",
                        budget=loss, supports=len(intervals),
                        groups=len({g for _,_,g in intervals}), drop=dropped,
                        gap=gap, start=l, stop=r, seconds=str(Fraction(gap,SPEED))))
    return output


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    print("Small workload checks passed:",small(),file=sys.stderr)
    print(json.dumps(study(sys.argv[1]),indent=2))
