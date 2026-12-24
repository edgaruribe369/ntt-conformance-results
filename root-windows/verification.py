#!/usr/bin/env python3
"""Independent exhaustive checks for sequential root catch-up."""
# SPDX-License-Identifier: MIT
from bisect import bisect_left, bisect_right
from dataclasses import dataclass
from itertools import accumulate, product
from random import Random


@dataclass(frozen=True)
class Window:
    budget: int
    count: int
    # Immediately before the first served successor.
    first: int
    last: int
    max_file: int


def exhaustive(sizes, windows, start, max_losses):
    """Evaluate all outage masks and enumerate feasible installed states."""
    outcomes = []
    for outages in product((False, True), repeat=len(windows)):
        if sum(outages) > max_losses:
            continue
        reachable = {start}
        for lost, w in zip(outages, windows):
            if lost:
                continue
            new = set(reachable)
            for begin in reachable:
                if begin < w.first:
                    continue
                for end in range(begin + 1, min(w.last, begin + w.count)+1):
                    delivered = sizes[begin:end]
                    if sum(delivered) <= w.budget and all(
                            size <= w.max_file for size in delivered):
                        new.add(end)
            reachable = new
        outcomes.append((max(reachable), outages))
    return min(outcomes)


def forward(sizes, windows, start, max_losses):
    prefix = tuple(accumulate(sizes, initial=0))

    def end_state(start, w):
        if start < w.first or start >= w.last:
            return start
        byte_end = bisect_right(prefix, prefix[start]+w.budget)-1
        largest = min(byte_end, start+w.count, w.last)
        for index in range(start, largest):
            if sizes[index] > w.max_file:
                return index
        return largest

    current = [(start, ())] * (max_losses+1)
    for w in windows:
        new = [(end_state(root,w), lost+(False,)) for root,lost in current]
        for losses, (root, lost) in enumerate(current[:-1],start=1):
            new[losses] = min(new[losses], (root,lost+(True,)))
        current = new
    return current[-1]


def inverse(sizes, windows, goal, max_losses):
    """Minimum initial persisted version for a universal deadline."""
    prefix = tuple(accumulate(sizes, initial=0))

    def preimage(needed, w):
        if needed > w.last:
            return needed
        last_barrier = max((i for i,s in enumerate(sizes[:needed],1)
                            if s > w.max_file),default=0)
        byte_start = bisect_left(prefix, prefix[needed]-w.budget)
        return min(needed,max(byte_start, needed-w.count, w.first, last_barrier))

    current = [goal] * (max_losses+1)
    for w in reversed(windows):
        new = [preimage(needed,w) for needed in current]
        for losses, needed in enumerate(current[:-1],start=1):
            new[losses] = max(new[losses], needed)
        current = new
    return current[-1]


def stress_check():
    rng = Random(810233)
    totals = [0,0,0]
    for _ in range(3000):
        n = rng.randint(1,8)
        sizes = tuple(rng.randint(1,8) for _ in range(n))
        windows = []
        last = 0
        first = 0
        for _ in range(rng.randint(1,7)):
            last = rng.randint(last,n)
            first = rng.randint(first,last)
            windows.append(Window(rng.randint(0,sum(sizes)),rng.randint(0,n),
                                  first,last,rng.randint(1,10)))
        max_losses = rng.randrange(len(windows)+1)
        bounds = []
        for start in range(n+1):
            optimum, _ = exhaustive(sizes,windows,start,max_losses)
            best, outage_mask = forward(sizes,windows,start,max_losses)
            assert best == optimum
            active = [w for w,lost in zip(windows,outage_mask) if not lost]
            assert len(windows)-len(active) <= max_losses
            assert exhaustive(sizes,active,start,0)[0] == best
            bounds.append(best)
            totals[1] += 1
        for goal in range(n+1):
            certificate = inverse(sizes,windows,goal,max_losses)
            assert certificate == next(start for start,v in enumerate(bounds) if v>=goal)
            totals[2] += 1
        totals[0] += 1
    print(dict(zip(('scenarios','forward_witnesses','inverse_certificates'),totals)))


if __name__ == '__main__':
    stress_check()
