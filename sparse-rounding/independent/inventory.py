# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent direct interval sizing and physical path replay."""
from fractions import Fraction as Q
from math import ceil
HALF=Q(1,2)


def integer_sizing(receipts, debits, floor):
    """Exact minimal opening and capacity for fixed nonnegative debits."""
    p = Q(0)
    c = Q(0)
    w = Q(0)
    for r, d in zip(receipts, debits):
        w += d - r
        p = max(p, floor + w)
    for a in range(len(debits)):
        for b in range(a, len(debits)):
            c = max(c, floor + sum(debits[a:b + 1]) - sum(receipts[a + 1:b + 1]))
    return ceil(p), ceil(max(p, c))


def physical_replay(receipts, debits, initial, capacity, floor):
    assert 0 <= initial <= capacity
    stock = initial
    for r, d in zip(receipts, debits):
        stock = min(capacity, stock + r) - d
        assert stock >= floor


