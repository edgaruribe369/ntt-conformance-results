"""Exact scheduling bounds for ordered, durable root updates."""
# SPDX-License-Identifier: MIT
from bisect import bisect_left, bisect_right
from dataclasses import dataclass
from itertools import accumulate


@dataclass(frozen=True)
class Window:
    payload: int
    rotations: int
    file_limit: int
    cost: int = 0
    name: str = "normal"

    def __post_init__(self):
        if min(self.payload, self.rotations, self.file_limit, self.cost) < 0:
            raise ValueError("window bounds and costs must be nonnegative")


class Chain:
    """State i means the first i files are durably installed."""

    def __init__(self, sizes):
        self.sizes = tuple(sizes)
        if any(size <= 0 for size in self.sizes):
            raise ValueError("sizes must be positive")
        self.prefix = tuple(accumulate(self.sizes, initial=0))
        self.oversize = {}

    def oversized(self, limit):
        if limit not in self.oversize:
            self.oversize[limit] = tuple(i for i,size in enumerate(self.sizes, 1)
                                          if size > limit)
        return self.oversize[limit]

    def advance(self, start, window):
        """Maximum installable state in one window."""
        block = self.oversized(window.file_limit)
        first = bisect_right(block, start)
        stop = block[first] - 1 if first < len(block) else len(self.sizes)
        size_stop = bisect_right(self.prefix, self.prefix[start]+window.payload) - 1
        return min(stop, size_stop, start+window.rotations)

    def preimage(self, target, window):
        """Least starting state guaranteed to reach target in one window."""
        block = self.oversized(window.file_limit)
        first = bisect_right(block, target)
        stop = block[first-1] if first else 0
        size_start = bisect_left(self.prefix, self.prefix[target]-window.payload)
        return max(stop, size_start, target-window.rotations)

    def requirements(self, calendar, budget, target=None):
        """Rows indexed by time and remaining disruption budget."""
        if budget < 0:
            raise ValueError("budget must be nonnegative")
        if any(not any(mode.cost==0 for mode in slot) for slot in calendar):
            raise ValueError("each window needs at least one normal mode")
        n = len(self.sizes)
        target = n if target is None else target
        if not 0 <= target <= n:
            raise ValueError("target outside chain")
        rows = [[target]*(budget+1) for _ in range(len(calendar)+1)]
        for time in range(len(calendar)-1, -1, -1):
            for remaining in range(budget+1):
                rows[time][remaining] = max(
                    self.preimage(rows[time+1][remaining-mode.cost], mode)
                    for mode in calendar[time] if mode.cost <= remaining)
        return rows

    def witness(self, calendar, budget, start, target=None):
        """Return a failing scenario and its progress, or None for guaranteed clients."""
        needed = self.requirements(calendar, budget, target)
        if start >= needed[0][budget]:
            return None
        trace = [start]
        scenario = []
        for time, modes in enumerate(calendar):
            for mode in modes:
                if mode.cost > budget:
                    continue
                endpoint = self.advance(start, mode)
                if endpoint < needed[time+1][budget-mode.cost]:
                    scenario.append(mode)
                    trace.append(endpoint)
                    start = endpoint
                    budget -= mode.cost
                    break
            else:
                raise AssertionError("no losing move for an uncertified state")
        assert trace[-1] < needed[-1][0]
        return scenario, trace
