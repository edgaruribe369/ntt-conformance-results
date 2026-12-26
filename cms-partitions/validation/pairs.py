"""Exhaustive two-width group profile oracle for a small DER boundary example.

No optimizer imports. As a standalone script use only Python's standard library.
The --encode option additionally regenerates and checks four local fixture sizes.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from itertools import product
import sys
from pathlib import Path


def profiles(low, high, floor=(0, 1)):
    """Enumerate unordered multisets of nonzero (low, high) groups."""
    if low == high == 0:
        yield ()
        return
    for pair in product(range(low + 1), range(high + 1)):
        if pair >= floor:
            for rest in profiles(low - pair[0], high - pair[1], pair):
                yield (pair,) + rest


def sorted_cuts(low, high):
    """Every way of cutting the sorted list of widths, even unbalanced ones."""
    recipients = [(0, 1)] * high + [(1, 0)] * low
    for cuts in product((False, True), repeat=len(recipients) - 1):
        i = j = 0
        blocks = []
        for (u, v), cut in zip(recipients, cuts + (True,)):
            i += u
            j += v
            if cut:
                blocks.append((i, j))
                i = j = 0
        yield tuple(blocks)


def evaluate(low, high, sizes, a=1):
    """Return exact best scores, plans and counts for free and sorted cases."""
    for generator in (profiles, sorted_cuts):
        count = 0
        best = None
        for plan in generator(low, high):
            value = sum((a + i + j) * sizes[i, j] for i, j in plan)
            if best is None or value < best[0]:
                best = value, plan
            count += 1
        yield best[0], best[1], count


def boundary(encode=False):
    # At 54 KiB, the only changing DER header widths for 1..12 recipients
    # are the nested AuthEnvelopedData, explicit wrapper and ContentInfo.
    # Its content length is 55296 + 76 + recipient bytes.
    def wrapped(payload):
        assert 256 <= payload < 2**24
        return payload + (4 if payload < 65536 else 5)

    sizes = {}
    for i, j in product(range(7), repeat=2):
        if i + j == 0:
            continue
        x = 1224*i + 1704*j
        inner = 3 + (4 + x) + (4 + 11 + 32 + 4 + 55296) + 18
        sizes[i, j] = wrapped(13 + wrapped(wrapped(inner)))
    assert [sizes[p] for p in [(6, 0), (0, 6), (5, 1), (1, 5)]] == [
        62741, 65624, 63221, 65141]
    free, restricted = evaluate(6, 6, sizes)
    assert (free[0], restricted[0]) == (898534, 898555)
    assert restricted[2] == 2**11
    print('All profiles', free)
    print('Sorted cuts', restricted)
    if encode:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        from fixture import keys, encode as make
        low = list(keys(6, 768))
        high = list(keys(6, 1024))
        for i, j in [(6, 0), (0, 6), (5, 1), (1, 5)]:
            data, widths = make(low[:i] + high[:j], bytes(55296))
            assert sorted(widths) == [1224]*i + [1704]*j
            assert len(data) == sizes[i, j]
        print('Four local DER lengths matched')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    boundary('--encode' in sys.argv)
