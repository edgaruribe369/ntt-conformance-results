# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact causal rounding of fractional relay allocations."""
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache


@lru_cache(maxsize=None)
def top_bound(routes, size):
    if not 0 <= size <= routes:
        raise ValueError("invalid subset size")
    return size * sum((Fraction(1, j) for j in range(size + 1, routes + 1)), Fraction(0))


def buffers(routes, masks):
    opening, capacity = [], []
    for mask in masks:
        if not 0 < mask < 1 << routes:
            raise ValueError("invalid route membership")
        size = mask.bit_count()
        lower = top_bound(routes, routes - size)
        opening.append(int(lower))
        capacity.append(int(lower + top_bound(routes, size)))
    return tuple(opening), tuple(capacity)


def top_counts(levels, demand):
    """Select the largest demand scores from unit-spaced descending streams."""
    if not levels or type(demand) is not int or demand < 0:
        raise ValueError("empty routes or invalid demand")
    if demand == 0:
        return (0,) * len(levels)
    heads = tuple(level // 1 for level in levels)
    descending = sorted(heads, reverse=True)
    head_sum = 0
    for active, head in enumerate(descending, 1):
        head_sum += head + 1
        numerator = head_sum - demand
        if active == len(descending) or numerator >= active * (descending[active] + 1):
            low = numerator // active
            break
    counts = [max(0, head - low) for head in heads]
    remaining = demand - sum(counts)
    candidates = sorted(
        (i for i, head in enumerate(heads) if head >= low),
        key=lambda i: (-(levels[i] - heads[i]), i),
    )
    assert 1 <= remaining <= len(candidates)
    for i in candidates[:remaining]:
        counts[i] += 1
    return tuple(counts)


def step(discrepancy, allocation, tie_order=None):
    """Round one node and retain its exact discrepancy for all children."""
    if any(type(v) is not int and not isinstance(v, Fraction)
           for v in (*discrepancy, *allocation)):
        raise TypeError("rounding requires exact integers or fractions")
    old = tuple(map(Fraction, discrepancy))
    targets = tuple(map(Fraction, allocation))
    if not old or len(old) != len(targets) or any(x < 0 for x in targets) or sum(old) != 0:
        raise ValueError("invalid discrepancy or allocations")
    demand = sum(targets)
    if demand.denominator != 1:
        raise ValueError("demand must be integral")
    if len(old) == 2 and tie_order is None:
        first = (old[0] + targets[0]) // 1
        counts = (first, int(demand) - first)
        if not 0 <= old[0] < 1 or min(counts) < 0:
            raise ValueError("invalid two-route cumulative-floor state")
    else:
        order = tuple(range(len(old))) if tie_order is None else tuple(tie_order)
        if sorted(order) != list(range(len(old))):
            raise ValueError("invalid tie order")
        selected = top_counts(tuple(old[i] + targets[i] for i in order), int(demand))
        reordered = [0] * len(order)
        for index, count in zip(order, selected):
            reordered[index] = count
        counts = tuple(reordered)
    return counts, tuple(e + x - y for e, x, y in zip(old, targets, counts))


def round_tree(parents, fractional, route_count, tie_order=None):
    """Parents precede children. A parent of -1 has zero discrepancy."""
    if len(parents) != len(fractional) or route_count < 1:
        raise ValueError("invalid policy tree")
    zero = (Fraction(0),) * route_count
    integer, states = [], []
    for node, (parent, allocation) in enumerate(zip(parents, fractional)):
        if not -1 <= parent < node or len(allocation) != route_count:
            raise ValueError("invalid parent or allocation")
        inherited = zero if parent == -1 else states[parent]
        counts, state = step(inherited, allocation, tie_order)
        integer.append(counts)
        states.append(state)
    return tuple(integer), tuple(states)


@dataclass(frozen=True)
class Need:
    opening: tuple
    capacity: tuple


def required_buffers(paths, receipts, policy, masks, capacity, initial, floors=None):
    """Exact per-link additions for a fixed policy, before stock fit."""
    links = len(masks)
    floors = (0,) * links if floors is None else tuple(floors)
    if len(capacity) != links or len(initial) != links or len(floors) != links:
        raise ValueError("inconsistent link dimensions")
    if len(paths) != len(receipts) or any(not 0 <= i <= c for i, c in zip(initial, capacity)):
        raise ValueError("invalid receipt paths or opening inventory")
    opening, installed = [0] * links, [0] * links
    members = [tuple(j for j in range(m.bit_length()) if (m >> j) & 1) for m in masks]
    for path, branch in zip(paths, receipts):
        if len(path) != len(branch):
            raise ValueError("path length mismatch")
        for e, selected in enumerate(members):
            opening_term = initial[e]
            capacity_term = None
            for node, arrival in zip(path, branch):
                debit = sum(policy[node][j] for j in selected)
                fill = arrival[e]
                opening_term += fill - debit
                cap_before_service = capacity[e] if capacity_term is None else min(
                    capacity[e], capacity_term + fill
                )
                capacity_term = cap_before_service - debit
                opening[e] = max(opening[e], floors[e] - opening_term)
                installed[e] = max(installed[e], floors[e] - capacity_term)
    return Need(tuple(opening), tuple(installed))


def fitted_buffers(need, capacity, initial):
    fitted = tuple(max(c, i + a - k) for a, c, k, i in zip(
        need.opening, need.capacity, capacity, initial
    ))
    return Need(need.opening, fitted)


def round_policy(parents, fractional, masks):
    if not fractional:
        raise ValueError("supply at least one observation node")
    route_count = len(fractional[0])
    rounded, states = round_tree(parents, fractional, route_count)
    if route_count == 2:
        bound = ((0,) * len(masks), (0,) * len(masks))
    elif all(parent == -1 for parent in parents):
        one_slot = tuple(m.bit_count() * (route_count - m.bit_count()) // route_count for m in masks)
        bound = one_slot, one_slot
    else:
        bound = buffers(route_count, masks)
    return rounded, states, Need(*bound)
