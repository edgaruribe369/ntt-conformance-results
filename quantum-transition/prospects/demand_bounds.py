# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Reserve planning when only total demand and a per-slot demand cap are known.

Use nonnegative integral supplies, demand and cap in the same units. Demand
budgets and ordering choices are independent across blocks. No secret inputs.
"""
from collections import deque


def demand_summary(supply, total, cap, coarse=False):
    """Worst (net, prefix, suffix, segment). Empty intervals are allowed."""
    n = len(supply)
    if (not all(type(x) is int and x >= 0 for x in (*supply, total, cap))
            or total > n * cap):
        raise ValueError('inputs must be nonnegative integers and total <= n * cap')
    z = total - sum(supply)
    if total == 0:
        return z, 0, 0, 0
    q, rem = divmod(total, cap)
    if coarse:
        # Short intervals use the lowest supply values, in any order.
        lows = sorted(supply)
        u = sum(max(0, cap-x) for x in lows[:q])
        if rem:
            u += max(0, rem-lows[q])
        return z, u, u, u
    # prefix[j] is total production strictly before zero-based slot j.
    prefix = [0]
    for x in supply:
        prefix.append(prefix[-1]+x)
    # For lengths at most q, use the best suffix of cap - supply with
    # bounded length. For longer lengths only q+1 can improve the score.
    starts = deque([0])
    best = left = right = 0
    for j in range(1, n+1):
        d = min(total, cap*j)
        left = max(left, d-prefix[j])
        right = max(right, d-prefix[n]+prefix[n-j])
        while starts and starts[0] < j-q:
            starts.popleft()
        h = j*cap-prefix[j]
        if starts:
            i = starts[0]
            best = max(best, h-i*cap+prefix[i])
        if rem and j>=q+1:
            best = max(best, total-prefix[j]+prefix[j-q-1])
        while starts and starts[-1]*cap-prefix[starts[-1]] >= h:
            starts.pop()
        starts.append(j)
    return z, left, right, best


def combine(x, y):
    a,b,c,d = x
    e,f,g,h = y
    return a+e, max(b,a+f), max(g,c+e), max(d,h,c+f)


def reserve(blocks):
    h = (0,0,0,0)
    for block in blocks:
        h = combine(h, block)
    return h[3]
