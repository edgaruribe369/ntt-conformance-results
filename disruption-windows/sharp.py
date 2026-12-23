# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Sharp rank-anchor tradeoff. Python 3.10+, integer arithmetic, no packages.

Run python3 -B sharp.py. The independent obstruction check uses a finite
reachability calculation on all allowable per-block subsets. It does not
rely on the constructive witness templates.
"""
from itertools import combinations
import json

OFFSETS = (0, 1, 3, 5, 7)
# Rows in each template: short-only, long-only, continuous joint.
THREE = ((0, 3, 7),) * 3
FOUR = ((0, 3, 5, 7), (0, 1, 5, 7), (0, 2, 5, 7))
OPEN = ((0, 3, 5, 7), (0, 3, 5), (0, 3, 5, 9))
CLOSE = ((1, 5, 7), (0, 1, 5, 7), (1, 5, 7))


def witness(m, s, anchors):
    """Three schedules. Anchors are distinct one-based internal ranks."""
    if not 0 <= s <= m or m < 1:
        raise ValueError("invalid block counts")
    r = 4*m - s
    unpaid = sorted(anchors)
    if (len(unpaid) > 2*s or len(set(unpaid)) != len(unpaid)
            or any(not 1 < q < r for q in unpaid)):
        raise ValueError("invalid rank set or budget")
    tiles = []
    while m:
        f = m-s
        if f == 0:
            tiles.extend([THREE]*m)
            break
        if 2 not in unpaid and 3 not in unpaid:
            tiles.append(FOUR)
            unpaid = [q-4 for q in unpaid if q > 4]
            m -= 1
            continue
        if s < 1:
            raise ArithmeticError("no sacrifice left")
        if len(unpaid) == 1 or unpaid[1] > 4*f + 3:
            # First three and final tail cover every unpaid anchor.
            tiles.extend([THREE] + [FOUR]*f + [THREE]*(s-1))
            break
        q = unpaid[1]
        j = (q+3)//4
        if j == 1 or q == 4*j:
            # If q=4j, the next stretch starts at the same time on all
            # schedules. We can mark its first rank paid in advance.
            tiles.extend([THREE] + [FOUR]*(j-1))
        else:
            tiles.extend([OPEN] + [FOUR]*(j-2) + [CLOSE])
        used = 4*j-1
        unpaid = [z-used for z in unpaid[2:] if z > used]
        m -= j
        s -= 1
    return tuple(tuple(12*b+x for b, tile in enumerate(tiles) for x in tile[i])
                 for i in range(3))


def verify(m, s, anchors):
    """Verify actual times, including every two-step continuous constraint."""
    r = 4*m-s
    short, long, cont = witness(m, s, anchors)
    for seq in (short, long, cont):
        if len(seq) != r or seq[0] != 0 or seq[-1] != 12*m-5:
            raise ArithmeticError(("rank or endpoints", m, s, anchors, seq))
    if any(x % 12 not in OFFSETS for seq in (short, long) for x in seq):
        raise ArithmeticError("ineligible discrete time")
    for seq, k, width in ((short, 1, 2), (long, 1, 1), (long, 2, 5),
                           (cont, 1, 2), (cont, 2, 5)):
        if any(y-x < width for x, y in zip(seq, seq[k:])):
            raise ArithmeticError(("quota", seq, k, width))
    if any(not short[q-1] == long[q-1] == cont[q-1] for q in anchors):
        raise ArithmeticError(("anchor", m, s, anchors))
    if r-3*(m-1) != m-s+3:
        raise ArithmeticError("signed score")


def block_options(rules):
    """All legal subsets by literal half-open windows, including the empty set."""
    out = []
    for n in range(len(OFFSETS)+1):
        for seq in combinations(OFFSETS, n):
            if all(sum(x <= t < x+w for t in seq) <= k
                   for k, w in rules for x in OFFSETS):
                out.append(seq)
    return out


SHORT = block_options([(1, 2)])
LONG = block_options([(1, 1), (2, 5)])


def discrete_pair_exists(m, r, anchors):
    """Independent, more permissive feasibility test.

    Do not demand agreement of the first or last ranks or a continuous
    witness. In both schedules enumerate every legal subset in each block.
    """
    must = set(anchors)

    def rows(choices):
        # Group new prefix counts by anchored coordinates appearing in
        # this block. A missing coordinate cannot be recovered by a later
        # block because their time supports are disjoint.
        by_count = []
        for p in range(r+1):
            outcomes = {}
            for seq in choices:
                if p+len(seq) <= r:
                    key = tuple((i, t) for i, t in enumerate(seq, p+1) if i in must)
                    outcomes.setdefault(key, set()).add(p+len(seq))
            by_count.append(outcomes)
        return by_count

    left, right = rows(SHORT), rows(LONG)
    states = {(0, 0)}
    cap = max(map(len, SHORT+LONG))
    for b in range(m):
        minimum = r - (m-b-1)*cap
        new = set()
        for x, y in states:
            for key in left[x].keys() & right[y].keys():
                for i in left[x][key]:
                    for j in right[y][key]:
                        if min(i, j) >= minimum:
                            new.add((i, j))
        if not new:
            return False
        states = new
    return (r, r) in states


def separating_ranks(s):
    """The first 2s+1 ranks of 2,4,5,7,8,10,11,..."""
    return (2,) + tuple(z for j in range(1, s+1) for z in (3*j+1, 3*j+2))


def main():
    totals = {}
    for m in range(1, 7):
        count = 0
        for s in range(m+1):
            r = 4*m-s
            # Every smaller set is contained in at least one such set.
            for anchors in combinations(range(2, r), min(2*s, r-2)):
                verify(m, s, anchors)
                count += 1
        totals[m] = count

    obstructions = controls = 0
    for m in range(1, 21):
        for s in range(m):
            r = 4*m-s
            anchors = separating_ranks(s)
            if len(anchors) != 2*s+1 or max(anchors) >= r:
                raise ArithmeticError("invalid separator")
            if discrete_pair_exists(m, r, anchors):
                raise ArithmeticError(("obstruction failed", m, s))
            obstructions += 1
            if not discrete_pair_exists(m, r, anchors[:-1]):
                raise ArithmeticError(("control failed", m, s))
            verify(m, s, anchors[:-1])
            controls += 1

    print(json.dumps({
        "model": "constructed blocks, no field observations",
        "maximal_sets_by_block_count": totals,
        "maximal_sets_total": sum(totals.values()),
        "independent_infeasibility_checks": obstructions,
        "independent_controls_one_anchor_removed": controls,
    }, indent=2))


if __name__ == "__main__":
    main()
