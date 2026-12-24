# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe

from itertools import product
from random import Random

from workloads import cases, nominal_slot, topology


def respects_fixed_policy(case, initial, capacities):
    if any(x > c for x, c in zip(initial, capacities)):
        return False
    for path in case.receipts:
        stocks = initial.copy()
        for arrivals, split in zip(path, case.fixed_policy):
            for e, cap in enumerate(capacities):
                shares = sum(split[i] for i, route in enumerate(case.routes) if e in route)
                stocks[e] = min(cap, stocks[e] + arrivals[e]) - shares
                if stocks[e] < 0:
                    return False
    return True


def test_static_nominal():
    rand = Random(9821903)
    checked = 0
    for name, count in product(("parallel", "group", "crossing"), (3, 4, 5)):
        links, routes, masks = topology(name, count)
        for _ in range(32):
            available = tuple(rand.randrange(5) for _ in links)
            bound = min(available[e] for e, m in enumerate(masks) if m.bit_count() == count)
            options = product(range(bound + 1), repeat=count)
            expected = max(
                sum(split) for split in options if all(
                    sum(split[i] for i, route in enumerate(routes) if e in route) <= cap
                    for e, cap in enumerate(available)
                )
            )
            assert nominal_slot(available, masks, count) == expected
            checked += 1
    return checked


def test_cases():
    inventory_sets = tuple(cases())
    assert len(inventory_sets) == len({c.case_id for c in inventory_sets}) == 102
    assert len(tuple(cases(include_fixed=False))) == 51
    boundaries = stocks = caps = 0
    for c in inventory_sets:
        assert len(c.receipts) == len(set(c.receipts)) == 8
        assert len(c.demands) == 10 and all(len(path) == 10 for path in c.receipts)
        assert all(len(row) == len(c.links) for path in c.receipts for row in path)
        assert all(a >= 0 for path in c.receipts for row in path for a in row)
        assert all(0 <= s <= b for s, b in zip(c.initial, c.capacities))
        for route in c.routes:
            path = [c.links[e] for e in route]
            assert path[0][0] == "S" and path[-1][1] == "T"
            assert all(a[1] == b[0] for a, b in zip(path, path[1:]))
            assert len({edge[0] for edge in path}) == len(path)
        immediate, delayed, blind = map(c.observations, (0, 2, 10))
        assert all(
            full[t] == path[:t + 1] and lag[t] == path[:max(t - 1, 0)] and hidden[t] == ()
            for path, full, lag, hidden in zip(c.receipts, immediate, delayed, blind)
            for t in range(10)
        )
        if c.fixed_policy is None:
            continue
        assert tuple(map(sum, c.fixed_policy)) == c.demands
        assert respects_fixed_policy(c, list(c.initial), list(c.capacities))
        boundaries += 1
        for e, old in enumerate(c.initial):
            if old:
                reduced = list(c.initial)
                reduced[e] -= 1
                assert not respects_fixed_policy(c, reduced, list(c.capacities))
                stocks += 1
        for e, old in enumerate(c.capacities):
            if old:
                reduced = list(c.capacities)
                reduced[e] -= 1
                assert not respects_fixed_policy(c, list(c.initial), reduced)
                caps += 1
    assert boundaries == 51
    return len(inventory_sets), boundaries, stocks, caps


if __name__ == "__main__":
    print("Static supply diagnostic versus exhaustive allocations:", test_static_nominal())
    cases_count, boundary_count, stock_controls, cap_controls = test_cases()
    print("Inventory sets with shape, route continuity, and observation checks:", cases_count)
    print("Fixed-boundary policies verified across every scenario:", boundary_count)
    print("One-unit initial stock reductions that break the fixed split:", stock_controls)
    print("One-unit capacity reductions that break the fixed split:", cap_controls)
