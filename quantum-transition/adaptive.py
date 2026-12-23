# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact reserve planning with a bounded frontier and the tree as fallback."""
from fast_cost import choose_fast


WIDTH_LIMIT = 32


def choose_adaptive(parts, budget, prices=None):
    """Return (minimum cost, detailed indices starting at 1), or None.

    Use repeatable block sequences and exact arithmetic, such as integers.
    Requires O(n + k log(k+1)) time and O(k) extra space for n samples in k
    blocks with a fixed frontier bound, including when the fallback restarts.
    """
    return _plan(parts, budget, prices, WIDTH_LIMIT)


def _plan(parts, budget, prices, limit, trace=None):
    if budget < 0:
        return None
    if prices is None:
        prices = [1] * len(parts)
    elif len(prices) != len(parts) or any(value < 0 for value in prices):
        raise ValueError('one nonnegative price per block required')

    # States are (lowest reachable prefix total, expense, list of chosen indices).
    # Descending floor and strictly descending expense. Prefix includes time zero.
    states = [(0, 0, None)]
    total = low = 0
    for i, (block, price) in enumerate(zip(parts, prices), 1):
        # Check fully ordered feasibility while computing both reporting modes.
        start = high = total
        up = 0
        for value in block:
            total += value
            if value > 0:
                if total - low > budget:
                    return None
                up += value
                if total > high:
                    high = total
            elif total < low:
                low = total
        # All incoming floors are at most the previous all-detailed minimum.
        # A coarse block can put its negative or positive entries first.
        coarse_floor = total - up
        need_d = high - budget
        need_c = start + up - budget
        if len(states) == 1:
            floor, cost, link = states[0]
            if floor < need_c:
                states[0] = (low, cost + price, (link, i))
            elif floor <= coarse_floor:
                pass
            elif coarse_floor == low:
                states[0] = (low, cost, link)
            elif price == 0:
                states[0] = (low, cost, (link, i))
            else:
                states = [(low, cost + price, (link, i)), (coarse_floor, cost, link)]
        else:
            # Keep the cheapest predecessor for each resulting floor.
            options = {}
            for floor, cost, link in states:
                if floor < need_d:
                    break
                if floor >= need_c:
                    c = coarse_floor if coarse_floor < floor else floor
                    options[c] = (cost, link)  # descending costs for coarse ties
                    if c == floor or c == low:
                        continue
                d = low if low < floor else floor
                prev = options.get(d)
                if prev is None or prev[0] > cost + price:
                    options[d] = (cost + price, (link, i))
            states = []
            for floor in sorted(options, reverse=True):
                cost, link = options[floor]
                if not states or cost < states[-1][1]:
                    states.append((floor, cost, link))
        if trace is not None:
            trace.append(len(states))
        if len(states) > limit:
            return choose_fast(parts, budget, prices)

    _, optimum, link = states[-1]
    selected = []
    while link is not None:
        link, i = link
        selected.append(i)
    return optimum, selected[::-1]
