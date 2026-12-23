# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exhaustive small tests for prescribed rank anchors on the sparse calendar.

Run with Python 3.10 or later. Ranks are one-based. For each anchor set we
may construct new witnesses. The first and last rank always match for free.
No data files or third-party packages are needed.
"""
from itertools import combinations
from math import comb
import json


PERIOD = 12
ELIGIBLE = (0, 1, 3, 5, 7)
CREDIT_TIME = 8
CREDIT = 3
SHORT = ((1, 2),)
LONG = ((1, 1), (2, 5))
JOINT = SHORT + LONG


def require(condition, explanation):
    if not condition:
        raise AssertionError(explanation)


def construct(m, s, anchors):
    """Build short, long and continuous schedules with 4*m-s starts each."""
    if not 0 <= s <= m or m < 1:
        raise ValueError("require 0 <= s <= m and m positive")
    anchors = set(anchors)
    rank = 4*m - s
    if not anchors.issubset(range(1, rank + 1)):
        raise ValueError("anchor outside schedule")
    anchors.difference_update((1, rank))
    if len(anchors) > s:
        raise ValueError("more than s interior anchors")

    schedules = ([], [], [])
    remaining = s
    for b in range(m):
        used = len(schedules[0])
        # Protect both interior positions of a prospective four-start block.
        # Each voluntary shortening consumes at least one distinct anchor.
        protected = used + 2 in anchors or used + 3 in anchors
        if remaining == m - b or protected:
            require(remaining > 0, "exhausted shortening budget")
            remaining -= 1
            blocks = ((0, 3, 7),) * 3
        else:
            blocks = ((0, 3, 5, 7), (0, 1, 5, 7), (0, 2, 5, 7))
        for schedule, offsets in zip(schedules, blocks):
            schedule.extend(PERIOD*b + t for t in offsets)
    require(remaining == 0, "unused shortening budget")
    return schedules


def feasible(events, rules):
    """Check literal half-open windows, shifted to their first event."""
    return all(sum(x <= y < x + width for y in events) <= quota
               for x in events for quota, width in rules)


def exact_sparse_peak(m):
    """Independently enumerate joint choices within each block and all intervals."""
    # A window cannot hit two blocks. Thus for a fixed interval we can sum
    # each block's best contribution before maximizing over intervals.
    require(PERIOD - max(ELIGIBLE) >= max(w for _, w in JOINT), "coupled blocks")
    possible = [events for size in range(len(ELIGIBLE) + 1)
                for events in combinations(ELIGIBLE, size) if feasible(events, JOINT)]
    rows = [PERIOD*b + x for b in range(m) for x in (*ELIGIBLE, CREDIT_TIME)]
    peak = 0
    for i, left in enumerate(rows):
        for right in rows[i:]:
            value = 0
            for b in range(m):
                lo, hi = left - PERIOD*b, right - PERIOD*b
                value += max(sum(lo <= x <= hi for x in choice) for choice in possible)
                if lo <= CREDIT_TIME <= hi:
                    value -= CREDIT
            peak = max(peak, value)
    return peak


def check(m, s, anchors):
    n = 4*m - s
    # Pass the two free outer ranks explicitly, even at s=0.
    marked = (1, *anchors, n)
    schedules = construct(m, s, marked)
    require(all(len({seq[i-1] for seq in schedules}) == 1 for i in marked),
            "anchor times disagree")
    for index, (seq, rules) in enumerate(zip(schedules, (SHORT, LONG, JOINT))):
        require(len(seq) == n, "wrong rank")
        require(seq[0] == 0 and seq[-1] == PERIOD*(m-1) + 7, "wrong endpoints")
        require(all(x < y for x, y in zip(seq, seq[1:])), "unordered times")
        if index < 2:
            require(all(t % PERIOD in ELIGIBLE for t in seq), "off-calendar event")
        require(feasible(seq, rules), "violated window")
        credits = sum(seq[0] <= PERIOD*b + CREDIT_TIME <= seq[-1] for b in range(m))
        require(len(seq) - CREDIT*credits == m - s + 3, "wrong endpoint score")
    # This checks every pair of ranks of the common continuous witness.
    continuous = schedules[2]
    for i, x in enumerate(continuous):
        for j in range(i+1, n):
            pairs, rest = divmod(j-i, 2)
            require(continuous[j] - x >= 5*pairs + 2*rest, "short continuous span")


def main():
    rows = []
    for m in range(1, 7):
        peak = exact_sparse_peak(m)
        require(peak == 3, "joint peak")
        counts = []
        for s in range(m + 1):
            n = 4*m - s
            tested = 0
            for a in range(s + 1):
                for anchors in combinations(range(2, n), a):
                    check(m, s, anchors)
                    tested += 1
            require(tested == sum(comb(n-2, a) for a in range(s+1)), "coverage")
            counts.append(tested)
        rows.append(dict(blocks=m, joint_peak=peak, cases_by_s=counts, cases=sum(counts)))
    print(json.dumps(dict(rows=rows, total=sum(row["cases"] for row in rows)), indent=2))


if __name__ == "__main__":
    main()
