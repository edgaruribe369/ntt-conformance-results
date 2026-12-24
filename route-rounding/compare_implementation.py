# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Cross-check the release implementation against independent control code."""

from fractions import Fraction
from random import Random

from controls import add_reserves, bucket, exact_requirements, round_policy as control_round
from oracle import Model, Slot, observations, replay

from rounding import fitted_buffers, required_buffers, round_policy, top_counts


def main():
    random = Random(4852)
    for _ in range(2500):
        a = tuple(Fraction(random.randrange(-100, 100), random.randrange(1, 13))
                  for _ in range(random.randrange(1, 15)))
        d = random.randrange(0, 1000)
        assert bucket(a, d) == top_counts(a, d)

    policies = 0
    for trial in range(300):
        n = random.randrange(2, 10)
        horizon = random.randrange(1, 7)
        groups = tuple(tuple(sorted(random.sample(range(n), random.randrange(1, n + 1))))
                       for _ in range(n + 2))
        masks = tuple(sum(1 << j for j in group) for group in groups)
        paths = []
        for branch in range(3):
            paths.append(tuple(Slot((trial + t) % 5,
                                    branch if t % 2 else 0,
                                    tuple(random.randrange(0, 5) for _ in groups))
                               for t in range(horizon)))
        table = {}
        indices = {}
        parents = []
        path_indices = []
        for path in paths:
            obs = observations(path)
            row = []
            for end, slot in enumerate(path, 1):
                key = obs[:end]
                if key not in indices:
                    indices[key] = len(indices)
                    parents.append(-1 if end == 1 else indices[key[:-1]])
                    weight = [1 + random.randrange(6) for _ in range(n)]
                    table[key] = tuple(Fraction(slot.demand * count, sum(weight)) for count in weight)
                row.append(indices[key])
            path_indices.append(tuple(row))

        rounded, states, theorem = round_policy(parents, tuple(table.values()), masks)
        g = dict(zip(table, rounded))
        if n > 2:
            alt, errors = control_round(table, n)
            assert g == alt
            assert dict(zip(table, states)) == {key: errors[key] for key in table}

        floors = tuple(random.randrange(0, 4) for _ in groups)
        template = Model(tuple(paths), n, groups, (0,) * len(groups), (0,) * len(groups), floors)
        cap, stock = exact_requirements(template, table)
        exact = Model(tuple(paths), n, groups, cap, stock, floors)
        assert replay(exact, table)
        receiving = tuple(tuple(slot.receipt for slot in path) for path in paths)
        raw = required_buffers(path_indices, receiving, rounded, masks, cap, stock, floors)
        raw_cap, raw_stock = exact_requirements(template, g)
        assert raw.opening == tuple(max(0, x - s) for x, s in zip(raw_stock, stock))
        assert raw.capacity == tuple(max(0, x - c) for x, c in zip(raw_cap, cap))
        universal_cap = tuple(c + a for c, a in zip(cap, theorem.capacity))
        universal_stock = tuple(s + a for s, a in zip(stock, theorem.opening))
        assert replay(Model(tuple(paths), n, groups, universal_cap, universal_stock, floors), g)
        fit = fitted_buffers(raw, cap, stock)
        actual_cap = tuple(c + a for c, a in zip(cap, fit.capacity))
        actual_stock = tuple(s + a for s, a in zip(stock, fit.opening))
        assert all(s <= c for s, c in zip(actual_stock, actual_cap))
        assert replay(Model(tuple(paths), n, groups, actual_cap, actual_stock, floors), g)
        assert replay(add_reserves(exact), g)
        policies += 1

    print("release water fill compares bit-exactly to independent cutoff in 2,500 cases")
    print("release policy and both sizing modes passed", policies, "exact rational workload comparisons")


if __name__ == "__main__":
    main()
