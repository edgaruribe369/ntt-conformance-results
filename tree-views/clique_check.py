"""Exhaustive small-instance validation of the affine tree criterion.
Copyright (c) 2026 Edgar Uribe
SPDX-License-Identifier: MIT
"""
from itertools import combinations
from random import Random
from oracle import partitions


def check(paths, a, h, b):
    n = len(paths)

    def cost(g):
        return (a+sum(h[i] for i in g))*len(set().union(*(paths[i] for i in g)))

    solo = sum(cost([i]) for i in range(n))
    gain = {(i, j): cost([i])+cost([j])-cost([i, j])
            for i, j in combinations(range(n), 2)}
    best = (solo, -n)
    violations = 0
    count = 0
    for groups in partitions(n, b):
        count += 1
        value = (sum(map(cost, groups)), -len(groups))
        if value < best:
            best = value
            violations = 0
        if value == best:
            violations += any(gain[p] <= 0 for g in groups for p in combinations(g, 2))
    assert violations == 0
    assert (best[0] < solo) == (b >= 2 and max(gain.values(), default=0) > 0)
    return count


def main():
    rng = Random(781)
    cases = counts = 0
    for n in range(2, 9):
        for _ in range(32):
            # Each vertex inherits the path to its unique parent before
            # extending it by a chain. Attach distinct terminal edges.
            junctions = [set()]
            for k in range(1, 2*n):
                junctions.append(rng.choice(junctions) |
                                 {(k, r) for r in range(rng.randint(1, 4))})
            paths = [rng.choice(junctions) | {(-1, i)} for i in range(n)]
            h = [rng.randint(1, 7) for _ in range(n)]
            a = rng.randint(1, 25)
            b = rng.randint(1, n)
            counts += check(paths, a, h, b)
            cases += 1
    print(cases, "affine tree cases,", counts, "partitions verified.")
    paths = [{1, 2}, {2, 3}, {1, 3}]
    from oracle import score
    values = sorted(score(g, paths, lambda s: 3+2*s) for g in partitions(3, 3))
    assert values == [27, 30, 31, 31, 31]
    print("Nonlaminar control costs", values)


if __name__ == '__main__':
    main()
