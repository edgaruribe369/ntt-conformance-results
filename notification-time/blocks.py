# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Two batches when h of N-1 boundaries will be left unread (Theorem 3)."""
from itertools import combinations_with_replacement, pairwise


def groups(N, h):
    """Return first-batch ranks (1-based, excluding the horizon endpoints)."""
    if not 1 <= h < N:
        raise ValueError('require 1 <= h < N')
    b = N//(h+1)
    return [i*N//b for i in range(1, b)]


def complete(N, h, T, times):
    """times is a mapping of first-batch ranks to times, with origin zero."""
    ranks = groups(N, h)
    if set(times) != set(ranks) or T <= 0:
        raise ValueError('unexpected ranks or horizon')
    dates = [0]+[times[i] for i in ranks]+[T]
    if dates != sorted(dates):
        raise ValueError('inconsistent times')
    cuts = [0]+ranks+[N]
    j = min(range(len(cuts)-1), key=lambda i: dates[i+1]-dates[i])
    omit = range(cuts[j]+1, cuts[j]+1+h)
    return [i for i in range(1, N) if i not in times and i not in omit]


def check():
    count = equal = 0
    for N in range(2, 11):
        for h in range(1, N):
            first = groups(N, h)
            b = N//(h+1)
            for x in combinations_with_replacement(range(5), N-1):
                dates = [0, *x, 4]
                second = complete(N, h, 4, {i: dates[i] for i in first})
                ranks = sorted([0, *first, *second, N])
                assert len(ranks) == len(set(ranks)) == N+1-h
                width = sum(dates[j]-dates[i] for i, j in pairwise(ranks) if j-i > 1)
                assert b*width <= 4
                count += 1
            if N % (h+1) == 0:
                second = complete(N, h, N, {i: i for i in first})
                ranks = sorted([0, *first, *second, N])
                assert sum(j-i for i, j in pairwise(ranks) if j-i > 1) == h+1
                equal += 1
    return count, equal


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    print('Schedules and budgets, exact partitions:', *check())
