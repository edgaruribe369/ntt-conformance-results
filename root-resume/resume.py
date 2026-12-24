"""Exact planning for sequential roots and an untrusted partial download."""
# SPDX-License-Identifier: MIT
from bisect import bisect_left, bisect_right
from dataclasses import dataclass
from itertools import accumulate
from functools import lru_cache


@dataclass(frozen=True)
class Window:
    payload: int
    rotations: int
    file_cap: int
    cost: int = 0
    reset: bool = False
    name: str = "available"

    def __post_init__(self):
        fields = (self.payload, self.rotations, self.file_cap, self.cost)
        if any(not isinstance(field,int) or field < 0 for field in fields):
            raise ValueError("window limits and disruption cost must be nonnegative integers")


class Chain:
    def __init__(self, sizes):
        self.sizes = tuple(sizes)
        if any(not isinstance(size,int) or size <= 0 for size in self.sizes):
            raise ValueError("file sizes must be positive integers")
        self.ends = tuple(accumulate(self.sizes,initial=0))
        self._oversized = {}

    def root_index(self, progress):
        return bisect_right(self.ends,progress)-1

    def _over_cap(self, limit):
        if limit not in self._oversized:
            self._oversized[limit] = tuple(i for i,size in enumerate(self.sizes,1)
                                           if size > limit)
        return self._oversized[limit]

    def floor(self, progress, cache):
        """Largest valid persistent state at or below this byte position."""
        boundary = self.ends[self.root_index(progress)]
        return min(progress,boundary+cache)

    def ceil(self, progress, cache):
        """Smallest valid persistent state at or above this byte position."""
        i = self.root_index(progress)
        if progress <= self.ends[i]+cache:
            return progress
        return self.ends[i+1]

    def advance(self, x, win, cache):
        if win.reset:
            x = self.floor(x,0)
        i = self.root_index(x)
        oversized = self._over_cap(win.file_cap)
        j = bisect_right(oversized,i)
        cap = len(self.sizes) if j==len(oversized) else oversized[j]-1
        end = min(x+win.payload,self.ends[min(cap,i+win.rotations)])
        return max(x,self.floor(end,cache))

    def preimage(self, target, win, cache):
        """Least valid starting byte state whose endpoint meets the target."""
        if not 0 <= target <= self.ends[-1]:
            raise ValueError("target outside chain")
        target = self.ceil(target,cache)
        j = bisect_left(self.ends,target)
        oversized = self._over_cap(win.file_cap)
        bad = bisect_right(oversized,j)
        last_bad = oversized[bad-1] if bad else 0
        admitted = max(0,j-win.rotations,last_bad)
        needed = min(target,max(target-win.payload,self.ends[admitted]))
        return self.ceil(needed,0 if win.reset else cache)

    def thresholds(self, calendar, disruption, cache, target=None):
        """Least byte states guaranteeing target for every admitted mode path."""
        if disruption < 0 or cache < 0:
            raise ValueError("negative cache or budget")
        if any(not any(w.cost==0 for w in slot) for slot in calendar):
            raise ValueError("each window must have a zero-cost mode")
        if target is None:
            target = self.ends[-1]
        elif not 0<=target<=self.ends[-1]:
            raise ValueError("target outside chain")
        target = self.ceil(target,cache)
        rows = [None]*len(calendar)+[[target]*(disruption+1)]
        for t in range(len(calendar)-1,-1,-1):
            rows[t] = [max(self.preimage(rows[t+1][d-w.cost],w,cache)
                           for w in calendar[t] if w.cost<=d)
                       for d in range(disruption+1)]
        return rows

    def all_order_threshold(self, modes_by_type, counts, disruption, cache):
        """Least initial state for every interleaving of window types and modes."""
        if len(modes_by_type)!=len(counts) or any(k<0 for k in counts):
            raise ValueError("invalid type counts")
        if disruption<0 or cache<0:
            raise ValueError("negative disruption or cache")
        if any(not any(w.cost==0 for w in modes) for modes in modes_by_type):
            raise ValueError("each type must have a zero-cost mode")

        @lru_cache(None)
        def bound(remaining, budget):
            if not any(remaining):
                return self.ends[-1]
            threshold = 0
            for i,n in enumerate(remaining):
                if n:
                    tail = remaining[:i]+(n-1,)+remaining[i+1:]
                    for mode in modes_by_type[i]:
                        if mode.cost<=budget:
                            target = bound(tail,budget-mode.cost)
                            threshold = max(threshold,self.preimage(target,mode,cache))
            return threshold
        return bound(tuple(counts),disruption)

    def failure(self, calendar, disruption, cache, initial=0, target=None):
        """One allowed failing path, or None for a certified initial state."""
        rows = self.thresholds(calendar,disruption,cache,target)
        if initial>=rows[0][disruption]:
            return None
        positions, selected = [initial], []
        for t,modes in enumerate(calendar):
            for w in modes:
                if w.cost>disruption:
                    continue
                endpoint = self.advance(positions[-1],w,cache)
                if endpoint<rows[t+1][disruption-w.cost]:
                    selected.append(w)
                    positions.append(endpoint)
                    disruption -= w.cost
                    break
            else:
                raise AssertionError("no failing mode from noncertified position")
        return selected,positions

    def minimum_cache(self, calendar, disruption, initial=0):
        """Smallest cache that guarantees the final root, or None."""
        if initial not in self.ends:
            raise ValueError("initial state must have no partial root")
        lo,hi = 0,max(self.sizes,default=1)-1
        if self.thresholds(calendar,disruption,hi)[0][disruption]>initial:
            return None
        while lo<hi:
            mid = (lo+hi)//2
            if self.thresholds(calendar,disruption,mid)[0][disruption]<=initial:
                hi = mid
            else:
                lo = mid+1
        return lo
