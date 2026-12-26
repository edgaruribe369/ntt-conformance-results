# SPDX-License-Identifier: MIT
"""Independent mixed-loss minimum-cardinality verifier for the railway replay.

Run with the data directory as argv[1] and (optionally) the proposed JSON
solutions as argv[2]. Each proposal contains route, level and indices. Indices
are sorted and zero-based in the eligible (stock >= level) list.
The driver uses integer time ticks of 1/950 second.
"""
import json
import random
import sys
from itertools import combinations, groupby

from check_spans import FILES, read_trace, supports
from mixed import brute, worst


def options(group, tolerance):
    """Enumerate nonempty local subsets. The measured groups are small.

    Because right and left endpoints are nondecreasing, checking each
    internal jump over at most one omitted report suffices. If the batch
    itself is erased, there is no remaining internal gap to test.
    """
    for k in range(1, len(group)+1):
        for subset in combinations(group, k):
            if all(subset[min(i+2,k-1)][0]-subset[i][1] <= tolerance
                   for i in range(k-1)):
                yield (k, subset[0][0], subset[min(k-1,1)][0],
                       subset[-1][1], subset[max(k-2,0)][1])


def minimum(end, intervals, tolerance):
    """Process entire batches, retaining a frontier of four-coordinate states.

    Each coordinate is the minimum last surviving right endpoint after
    deleting up to (batch, extra report) = (0,0),(0,1),(1,0),(1,1)
    in that order. No survivor means endpoint zero. In any such state
    x >= y >= z >= w since losing a whole batch can remove the last
    report and at least as much as losing an individual.
    """
    states = {(0, 0, 0, 0): 0}
    for _, items in groupby(intervals, lambda r: r[2]):
        group = list(items)
        # All future left endpoints are no smaller. A state failing here
        # can never reconnect its worst surviving prefix to the horizon.
        states = {p:c for p,c in states.items() if p[-1]+tolerance >= group[0][0]}
        choices = list(options(group, tolerance))
        nxt = dict(states)  # omit entire batch
        for (x,y,z,w), cost in states.items():
            for k,first,second,last,penult in choices:
                # To keep the first report, all losses can be in the
                # prefix. To erase it alone, the prefix can lose a batch.
                if first > w+tolerance or second > z+tolerance:
                    continue
                # With one selected report the mixed worst case erases
                # it individually and an older batch. With two or more
                # erase this batch and an older report.
                candidate = (last,x,x,z) if k == 1 else (last,penult,x,y)
                if nxt.get(candidate, float("inf")) > cost+k:
                    nxt[candidate] = cost+k
        # All future transitions are monotone in all four coordinates.
        # Prefer cheaper states and within a tie larger endpoints first.
        states = {}
        for (x,y,z,w), c in sorted(nxt.items(),
                                   key=lambda t:(t[1],tuple(-v for v in t[0]))):
            if not any(X>=x and Y>=y and Z>=z and W>=w for X,Y,Z,W in states):
                states[x,y,z,w] = c
    return min((c for p,c in states.items() if p[-1]+tolerance >= end),
               default=None)


def check_small():
    """For each small instance compare the full optimum curve to enumeration."""
    rng = random.Random(390274)
    tests = subsets = 0
    for _ in range(500):
        intervals = []
        a = b = g = 0
        for _ in range(rng.randint(0,9)):
            a += rng.randrange(6)
            b = max(a,b+rng.randrange(6))
            g += rng.randrange(2)
            intervals.append((a,b,g))
        end = b+rng.randrange(6)
        curve = []
        for k in range(len(intervals)+1):
            values = [brute(end,intervals,ids)
                      for ids in combinations(range(len(intervals)),k)]
            curve.append(min(values))
            subsets += len(values)
        for d in range(end+1):
            expected = next((k for k,v in enumerate(curve) if v<=d),None)
            assert minimum(end,intervals,d)==expected
            tests += 1
    print("Exhaustive subset checks",subsets,"deadline checks",tests)


def verify(directory, proposals):
    pending = {(route,level) for route in FILES for level in (120000,600000,960000)}
    if proposals is not None:
        keyed = {(p["route"],p["level"]):p["indices"] for p in proposals}
        assert set(keyed)==pending and len(proposals)==len(keyed)
    for route in FILES:
        ts,xs = read_trace(directory,route)
        for level in (120000,600000,960000):
            end,intervals = supports(ts,xs,level,True)
            d = worst(end,intervals,range(len(intervals)))[0]
            opt = minimum(end,intervals,d)
            assert opt is not None
            if d:
                assert minimum(end,intervals,d-1) is None
            if proposals is not None:
                proposed = keyed[route,level]
                assert len(proposed)==opt
                assert worst(end,intervals,proposed)[0]==d
            print(route,level,"duration ticks",d,"minimum count",opt)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    check_small()
    if len(sys.argv)==3:
        with open(sys.argv[2],encoding="utf-8") as f:
            verify(sys.argv[1],json.load(f))
    else:
        verify(sys.argv[1],None)
