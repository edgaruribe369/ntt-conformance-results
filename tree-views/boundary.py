"""Exhaustive partition checks with exact measured framing costs.
Copyright (c) 2026 Edgar Uribe
SPDX-License-Identifier: MIT
"""
from csv import DictReader
from itertools import combinations
from random import Random
from oracle import partitions


def main():
    with open("sizes.csv", encoding="ascii") as f:
        sizes = {(int(r["payload"]), int(r["n768"]), int(r["n1024"])): int(r["total"])
                 for r in DictReader(f)}

    def solve(p, high, edges):
        n = len(high)

        def cost(g):
            nh = sum(high[i] for i in g)
            length = sum(w for leaves, w in edges if not leaves.isdisjoint(g))
            return sizes[p, len(g)-nh, nh] * length

        values = sorted(sum(map(cost, g)) for g in partitions(n, n))
        solo = sum(cost([i]) for i in range(n))
        pair = max(cost([i]) + cost([j]) - cost([i, j])
                   for i, j in combinations(range(n), 2))
        assert (values[0] < solo) == (pair > 0)
        return values, pair

    edges = [({0, 1, 2}, 33), ({1, 2}, 1218)] + [({i}, 1) for i in range(3)]
    values, _ = solve(63000, [1]*3, edges)
    assert values == [85542864, 85542906, 164475090, 164475396, 164475396]
    print("Measured DER mixed-sign example:", values)
    rng = Random(505)
    for p in (60000, 63000):
        no_merge = 0
        for _ in range(100):
            n = rng.randint(3, 7)
            high = [0, 1] * 4
            high = high[:n]
            rng.shuffle(high)
            edges = [({i}, rng.randint(100, 1500)) for i in range(n)]
            clades = [{i} for i in range(n)]
            while len(clades) > 1:
                a = clades.pop(rng.randrange(len(clades)))
                b = clades.pop(rng.randrange(len(clades)))
                clades.append(a | b)
                edges.append((a | b, rng.randint(1, 15)))
            _, pair = solve(p, high, edges)
            no_merge += pair <= 0
        print("Payload", p, "singleton optimal", no_merge, "of 100 exhaustive cases")


if __name__ == "__main__":
    main()
