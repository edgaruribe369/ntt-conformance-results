"""Exact partition score and witness when recipient widths have few values."""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from collections import Counter
from itertools import product


def optimal(widths, length, a=1):
    """Return objective, tuple of groups of recipient widths (not indices).

    length takes the sum of recipient widths. Cost per group is
    (a+members)*length(sum). Inputs must be interchangeable except width.
    Number of subcounts can grow rapidly with the number of distinct widths.
    """
    hist = Counter(widths)
    labels = sorted(hist)
    final = tuple(hist[k] for k in labels)
    empty = (0,) * len(labels)
    best, parent, charge = {empty: 0}, {}, {}
    for state in product(*(range(n + 1) for n in final)):
        if state == empty:
            continue
        group = tuple(x for x, n in zip(labels, state) for _ in range(n))
        charge[state] = (a + len(group)) * length(sum(group))
        # Ensure a distinguished remaining item is in the next group.
        first = next(i for i, v in enumerate(state) if v)
        best[state], parent[state] = min(
            (charge[part] + best[tuple(x - y for x, y in zip(state, part))], part)
            for part in product(*(range(int(i == first), n + 1)
                                  for i, n in enumerate(state)))
        )
    groups = []
    state = final
    while state != empty:
        p = parent[state]
        groups.append(tuple(x for x, n in zip(labels, p) for _ in range(n)))
        state = tuple(x - y for x, y in zip(state, p))
    return best[final], tuple(groups)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Enable assertions")
    from exhaustive import exhaustive
    from random import Random
    rng = Random(20261225)
    for _ in range(500):
        widths = [rng.choice((950, 1200, 1700)) for _ in range(rng.randrange(9))]
        price = rng.randrange(7)
        base = rng.randrange(40, 9000)
        step = rng.randrange(1300, 5900)

        def length(x):
            return base + x + 3 * (x >= step)

        score, groups = optimal(widths, length, price)
        assert Counter(v for g in groups for v in g) == Counter(widths)
        assert sum((price + len(g)) * length(sum(g)) for g in groups) == score
        assert exhaustive(widths, length, price)[0] == score
    print("500 exact count and witness checks passed")
