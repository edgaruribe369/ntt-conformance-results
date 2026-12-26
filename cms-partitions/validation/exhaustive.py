"""Small-instance oracle for one upload per group and one download per member.

All partitions are enumerated, including noncontiguous and unequal-size groups.
Labels are positions in the original input. No production solver is imported.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from itertools import product
from fractions import Fraction


def partitions(n):
    """Enumerate unlabeled partitions exactly once, in first-occurrence order."""
    blocks = []

    def recurse(i):
        if i == n:
            yield tuple(tuple(block) for block in blocks)
            return
        for block in blocks:
            block.append(i)
            yield from recurse(i + 1)
            block.pop()
        blocks.append([i])
        yield from recurse(i + 1)
        blocks.pop()

    yield from recurse(0)


def exhaustive(widths, length, a=1, *, max_size=None, group_count=None):
    """Return objective and witness. length receives total recipient bytes."""
    n = len(widths)
    if max_size is None:
        max_size = n
    best = None
    for plan in partitions(n):
        if group_count is not None and len(plan) != group_count:
            continue
        if any(len(group) > max_size for group in plan):
            continue
        total = 0
        for group in plan:
            cost = length(sum(widths[i] for i in group))
            total += a * cost
            for _ in group:
                total += cost
        if best is None or total < best[0]:
            best = total, plan
    if best is None:
        raise ValueError("no admissible partitions")
    return best


def contiguous(widths, length, a=1):
    """Independent enumeration of all cuts in descending width order."""
    d = sorted(widths, reverse=True)
    for cuts in product((False, True), repeat=len(d) - 1):
        ends = [i + 1 for i, flag in enumerate(cuts) if flag] + [len(d)]
        start = total = 0
        for end in ends:
            total += (a + end - start) * length(sum(d[start:end]))
            start = end
        yield total


def self_test():
    bell = (1, 1, 2, 5, 15, 52, 203, 877, 4140)
    for n, count in enumerate(bell):
        plans = set(partitions(n))
        assert len(plans) == count
        for plan in plans:
            assert sorted(i for group in plan for i in group) == list(range(n))
    # An illustrative single length step, not a measured message.
    widths = [1700, 1700, 950, 950]
    price = Fraction(1, 16)

    def length(x):
        return 62500 + x + int(62500 + x >= 65536)

    optimum, plan = exhaustive(widths, length, price)
    restricted = min(contiguous(widths, length, price))
    assert restricted - optimum == 2 + price
    print("step example", optimum, restricted, plan)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    self_test()
