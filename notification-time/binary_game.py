# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Backward induction over finite clocks for binary occupation-time queries.

A position is a tuple (number of consecutive spacings, duration in ticks).
Every batch is a subset of previously unexamined interior boundaries. The
reply consists of all their times, nondecreasing inside each current block.
Optimization here uses no product-capacity criterion. Python 3.10+.
"""
from functools import cache
from itertools import combinations, combinations_with_replacement, product, pairwise
import json


@cache
def replies(size, duration, selected):
    indices = (0, *selected, size)
    spans = [v-u for u, v in pairwise(indices)]
    outcomes = set()
    for dates in combinations_with_replacement(range(duration+1), len(selected)):
        ticks = (0, *dates, duration)
        # Subblocks of one spacing are determined and cannot add width.
        positive = tuple(sorted((n, b-a) for n, (a, b) in zip(spans, pairwise(ticks))
                                if n > 1 and b > a))
        outcomes.add(positive)
    return sorted(outcomes, key=lambda x: (-sum(v for _, v in x), x))


@cache
def solve(blocks, q, rounds):
    """Minimize residual width with at most q further queries."""
    worst_without_queries = sum(v for _, v in blocks)
    if not q or not rounds or not blocks:
        return worst_without_queries
    available = [(i, j) for i, (n, _) in enumerate(blocks) for j in range(1, n)]
    best = worst_without_queries
    for k in range(1, min(q, len(available))+1):
        for batch in combinations(available, k):
            # In the final batch each block can place its whole duration
            # on an unresolved child if one exists. This includes k=q.
            if k == q or rounds == 1:
                remaining = sum(v for i, (n, v) in enumerate(blocks)
                                if sum(b == i for b, _ in batch) < n-1)
                best = min(best, remaining)
                if not best:
                    return 0
                continue
            choices = [replies(n, v, tuple(j for b, j in batch if i == b))
                       for i, (n, v) in enumerate(blocks)]
            worst = 0
            for result in product(*choices):
                nxt = tuple(sorted(cell for group in result for cell in group))
                worst = max(worst, solve(nxt, q-k, rounds-1))
                if worst >= best:
                    break
            best = min(best, worst)
            if not best:
                return 0
    return best


def capacity(q, rounds):
    a, b = divmod(q, rounds)
    return (a+1)**(rounds-b)*(a+2)**b, a+1+int(b != 0)


def main():
    cases = []
    for q in range(1, 5):
        for r in range(1, 5):
            n, last = capacity(q, r)
            # At N=P, P ticks support the equal-block adversarial strategy.
            for size in range(2, n+2):
                ticks = n
                width = solve(((size, ticks),), q, r)
                assert (width < ticks) == (size <= n)
                if size == n:
                    assert width == n-last, (q, r, width)
                cases.append([q, r, size, ticks, width])
    return dict(columns=['queries','rounds','spacings','ticks','width_ticks'],
                cases=cases, count=len(cases))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    print(json.dumps(main(), separators=(',', ':')))
