# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Minimum-cost reporting under a reserve limit, including optimal plan recovery."""
from bisect import bisect_left, bisect_right
from reserve import summary


class _Tree:
    """Inclusive intervals. A score of -1 means that state has never been reached."""

    def __init__(self, size):
        self.end = size - 1
        self.best = [-1] * (4 * size)
        self.winner = [0] * (4 * size)
        self.extra = [0] * (4 * size)

    def _credit(self, node, amount):
        # A later point insertion must not inherit credits from before it existed.
        if self.best[node] >= 0:
            self.best[node] += amount
            self.extra[node] += amount

    def _push(self, node):
        amount = self.extra[node]
        if amount:
            self._credit(2 * node, amount)
            self._credit(2 * node + 1, amount)
            self.extra[node] = 0

    def prefix(self, end, node=1, lo=0, hi=None):
        """Best score and an attaining coordinate through end, including state zero."""
        if hi is None:
            hi = self.end
        if hi <= end:
            return self.best[node], self.winner[node]
        self._push(node)
        mid = (lo + hi) // 2
        if end <= mid:
            return self.prefix(end, 2 * node, lo, mid)
        left = self.best[2 * node], self.winner[2 * node]
        right = self.prefix(end, 2 * node + 1, mid + 1, hi)
        return left if left[0] >= right[0] else right

    def update(self, start, end, amount, *, insert=False, node=1, lo=0, hi=None):
        """Add on a range or raise one point. Return True for a strict point gain."""
        if hi is None:
            hi = self.end
        if start <= lo and hi <= end:
            if not insert:
                self._credit(node, amount)
                return False
            if amount <= self.best[node]:
                return False
            self.best[node], self.winner[node] = amount, lo
            return True
        self._push(node)
        mid = (lo + hi) // 2
        changed = False
        if start <= mid:
            changed = self.update(start, end, amount, insert=insert, node=2 * node, lo=lo, hi=mid)
        if mid < end:
            changed = self.update(start, end, amount, insert=insert, node=2 * node + 1, lo=mid+1, hi=hi)
        left = 2 * node
        top = left if self.best[left] >= self.best[left + 1] else left + 1
        self.best[node], self.winner[node] = self.best[top], self.winner[top]
        return changed


def _solve(parts, budget, prices, with_plan):
    if budget < 0:
        return None
    if prices is None:
        prices = [1] * len(parts)
    if len(parts) != len(prices) or any(c < 0 for c in prices):
        raise ValueError('one nonnegative price per block required')

    # The crossing maximum for i < j is A_i + B_j in reserve units.
    # Check detailed feasibility and mark right endpoints forced to be detailed.
    candidates = []
    total = 0
    prior = None
    for block, price in zip(parts, prices):
        net, p, s, m = summary(block)
        u = sum(v for v in block if v > 0)
        if m > budget or (prior is not None and prior + total + p > budget):
            return None
        forced = u > budget or (prior is not None and prior + total + u > budget)
        candidates.append((u - total - net, u + total, total + p, price, forced))
        total += net
        prior = s - total if prior is None else max(prior, s - total)

    # Remove left endpoints incompatible with even one later detailed block.
    # All remaining constraints involve two coarse endpoints.
    later = None
    free = []
    for j in range(len(candidates) - 1, -1, -1):
        a, b, detailed_b, price, forced = candidates[j]
        if not forced and (later is None or a + later <= budget):
            free.append((a, b, price, j))
        later = detailed_b if later is None else max(later, detailed_b)

    # State zero is the empty set. Other states index the largest coarse A.
    # Only the first position of each repeated coordinate can be reached.
    coords = sorted(a for a, _, _, _ in free)
    tree = _Tree(len(coords) + 1)
    tree.update(0, 0, 0, insert=True)
    if with_plan:
        # A state points to its last strict rise. Links are immutable, so a
        # later improvement of a predecessor state cannot corrupt an older plan.
        last_rise = [-1] * (len(coords) + 1)
        links = []
    for a, b, price, j in reversed(free):
        index = bisect_left(coords, a) + 1
        last = bisect_right(coords, budget - b)
        # Query before crediting any state, so this item is saved only once.
        score, prev = tree.prefix(min(index, last))
        if index <= last:
            tree.update(index, last, price)
        improved = tree.update(index, index, score + price, insert=True)
        if with_plan and improved:
            # Equal-coordinate transitions are already handled by the range add.
            links.append((last_rise[prev], j))
            last_rise[index] = len(links) - 1

    optimum = sum(prices) - tree.best[1]
    if not with_plan:
        return optimum
    pointer = last_rise[tree.winner[1]]
    rise = [False] * len(parts)
    while pointer != -1:
        pointer, j = links[pointer]
        rise[j] = True
    # A rise tests the OLD maximum, so it can be taken even when a > budget-b.
    # Between rises all compatible non-increasing choices are free to take.
    detailed = [True] * len(parts)
    current = None
    for a, b, _, j in reversed(free):
        if rise[j]:
            current = a
            detailed[j] = False
        elif current is not None and a <= current <= budget - b:
            detailed[j] = False
    return optimum, [j + 1 for j, selected in enumerate(detailed) if selected]


def choose_fast(parts, budget, prices=None):
    """Return (minimum cost, one-based detailed indices), or None if infeasible.

    Inputs match reserve.choose. Use exact arithmetic, e.g. integer prices.
    For n observations in k blocks the operation count is O(n + k log(k+1)).
    The additional working space, including plan recovery, is O(k).
    """
    return _solve(parts, budget, prices, True)


def minimum_cost(parts, budget, prices=None):
    """Cost alone, omitting the immutable links and recovery sweep."""
    return _solve(parts, budget, prices, False)
