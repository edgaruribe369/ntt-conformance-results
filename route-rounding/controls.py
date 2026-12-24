# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent exact arithmetic, LP/MILP controls, and counterexamples."""

from collections import Counter
from dataclasses import replace
from fractions import Fraction
from heapq import heapify, heappop, heappush
from itertools import combinations, product
from math import ceil, floor
from random import Random

from oracle import Model, Slot, enumerate_integer, observations, replay, solve, splits


def bucket(a, demand):
    if demand == 0:
        return (0,) * len(a)
    integer_parts = tuple(map(floor, a))
    largest = max(integer_parts)
    low = largest - demand + 1
    high = largest + 1
    while high - low > 1:
        level = (low + high) // 2
        if sum(max(0, p - level + 1) for p in integer_parts) >= demand:
            low = level
        else:
            high = level
    counts = [max(0, p - low) for p in integer_parts]
    candidates = sorted(
        (route for route, p in enumerate(integer_parts) if p >= low),
        key=lambda route: (integer_parts[route] - a[route], route),
    )
    for route in candidates[: demand - sum(counts)]:
        counts[route] += 1
    return tuple(counts)


def stream_heap(a, demand):
    scores = [(-x, route) for route, x in enumerate(a)]
    heapify(scores)
    counts = [0] * len(a)
    for _ in range(demand):
        score, route = heappop(scores)
        counts[route] += 1
        heappush(scores, (score + 1, route))
    return tuple(counts)


def water_fill(a, demand):
    if demand == 0:
        return (0,) * len(a)
    b = tuple(floor(x) + 1 for x in a)
    ordered = sorted(b, reverse=True)
    total = 0
    for count, height in enumerate(ordered, 1):
        total += height
        numerator = total - demand
        if count == len(ordered) or numerator >= count * ordered[count]:
            assert numerator <= count * height
            level = numerator // count
            break
    counts = [max(0, edge - level - 1) for edge in b]
    candidates = sorted(
        (route for route, edge in enumerate(b) if edge > level),
        key=lambda route: (b[route] - a[route], route),
    )
    for route in candidates[: demand - sum(counts)]:
        counts[route] += 1
    return tuple(counts)


def virtual_pour(previous, allocation):
    exact = sum(allocation)
    demand = int(exact)
    assert exact == demand
    e = list(previous)
    counts = [0] * len(previous)
    for _ in range(demand):
        e = [value + q / demand for value, q in zip(e, allocation)]
        j = max(range(len(e)), key=e.__getitem__)
        e[j] -= 1
        counts[j] += 1
    return tuple(counts)


def bound_table(routes):
    harmonics = [Fraction(0)]
    for index in range(1, routes + 1):
        harmonics.append(harmonics[-1] + Fraction(1, index))
    return tuple(k * (harmonics[routes] - harmonics[k]) for k in range(routes + 1))


def top_sums(values):
    result = [Fraction(0)]
    for value in sorted(values, reverse=True):
        result.append(result[-1] + value)
    return tuple(result)


def assert_majorized(after, before):
    result = top_sums(after)
    reference = top_sums(before)
    assert result[-1] == reference[-1]
    assert all(a <= b for a, b in zip(result, reference))


def round_policy(fractional, routes):
    errors = {(): (Fraction(0),) * routes}
    rounded = {}
    limits = bound_table(routes)
    for key in sorted(fractional, key=len):
        allocation = fractional[key]
        before = errors[key[:-1]]
        scores = tuple(a + x for a, x in zip(before, allocation))
        d = key[-1][0]
        take = bucket(scores, d)
        assert take == stream_heap(scores, d)
        assert take == water_fill(scores, d)
        e = tuple(a - n for a, n in zip(scores, take))
        assert all(a <= b for a, b in zip(top_sums(e), limits))
        virtual = virtual_pour(before, allocation)
        assert_majorized(e, tuple(a - n for a, n in zip(scores, virtual)))
        assert sum(take) == d and all(n >= 0 for n in take)
        rounded[key] = take
        errors[key] = e
    return rounded, errors


def add_reserves(model):
    a = bound_table(model.routes)
    counts = tuple(map(len, model.link_routes))
    return replace(
        model,
        capacity=tuple(c + floor(a[k] + a[model.routes - k]) for c, k in zip(model.capacity, counts)),
        initial=tuple(s + floor(a[model.routes - k]) for s, k in zip(model.initial, counts)),
    )


def exact_requirements(model, policy):
    """Linear scan for the minimum initial and installed stock of a fixed policy."""
    capacity = [0] * len(model.capacity)
    initial = [0] * len(model.initial)
    for path in model.paths:
        prefix = [0] * len(capacity)
        ending = [0] * len(capacity)
        obs = observations(path)
        for end, slot in enumerate(path, 1):
            allocation = policy[obs[:end]]
            for link, members in enumerate(model.link_routes):
                debit = sum(allocation[route] for route in members)
                receipt = slot.receipt[link]
                prefix[link] += debit - receipt
                ending[link] = debit + max(0, ending[link] - receipt)
                initial[link] = max(initial[link], ceil(model.floor[link] + prefix[link]))
                capacity[link] = max(capacity[link], ceil(model.floor[link] + ending[link]))
    return tuple(capacity), tuple(initial)


def check_bucket():
    cases = comparisons = 0
    alphabet = [Fraction(k, 2) for k in range(-3, 5)]
    for routes in (2, 3, 4):
        for a in product(alphabet, repeat=routes):
            for d in range(5):
                chosen = bucket(a, d)
                assert chosen == stream_heap(a, d)
                assert chosen == water_fill(a, d)
                e = tuple(v - n for v, n in zip(a, chosen))
                for other in splits(d, [d] * routes):
                    assert_majorized(e, tuple(v - n for v, n in zip(a, other)))
                    comparisons += 1
                cases += 1
    print("bucket, water fill, heap and exact majorization", cases, "score and demand cases", comparisons, "allocations")


def check_large_demand():
    a = (Fraction(10**18, 3), Fraction(10**18 + 5, 7), Fraction(-8, 11), Fraction(19, 13))
    for demand in (1, 99, 10**6, 10**12, 10**18):
        counts = bucket(a, demand)
        assert counts == water_fill(a, demand)
        selected = [a[j] - (n - 1) for j, n in enumerate(counts) if n]
        remaining = [a[j] - n for j, n in enumerate(counts)]
        assert min(selected) >= max(remaining) and sum(counts) == demand
    print("large-demand cutoff checked through 10^18 units")


def closure_counterexample():
    root = Slot(2, "first", (0, 0, 0))
    paths = (
        (root, Slot(3, "AB", (0, 0, 2))),
        (root, Slot(3, "AC", (0, 2, 0))),
    )
    model = Model(paths, 3, ((0,), (1,), (2,)), (2, 2, 2), (0, 0, 0), (0, 0, 0))
    viable = tuple(
        stock for stock in product(range(3), repeat=3)
        if enumerate_integer(replace(model, initial=stock))
    )
    x = (0, 1, 2)
    assert x not in viable and solve(replace(model, initial=x)) is None
    minima = tuple(
        min(sum(stock[i] for i in selected) for stock in viable)
        for k in (1, 2, 3)
        for selected in combinations(range(3), k)
    )
    leq = tuple(
        sum(x[i] for i in selected)
        for k in (1, 2, 3)
        for selected in combinations(range(3), k)
    )
    assert minima == (0, 0, 0, 1, 1, 1, 3)
    assert all(value >= need for value, need in zip(leq, minima))
    print("three-route envelope counterexample", len(viable), "viable of 27 integer stocks", minima)


def four_route_gap():
    pairs = tuple(combinations(range(4), 2))
    paths = ((Slot(2, "fixed", (0,) * len(pairs)),),)
    model = Model(paths, 4, pairs, (1,) * len(pairs), (1,) * len(pairs), (0,) * len(pairs))
    policy = solve(model)
    assert tuple(policy.values()) == ((Fraction(1, 2),) * 4,)
    assert solve(model, integer=True) is None and not enumerate_integer(model)
    rounded, _ = round_policy(policy, model.routes)
    assert replay(add_reserves(model), rounded)
    print("four-route gap confirmed by exact rational replay, exhaustive splits and MILP")


def three_route_storage_gap():
    paths = []
    for target in range(3):
        refills = tuple(0 if j == target else 2 for j in range(3))
        for refill in range(3):
            if refill == target:
                continue
            paths.append((
                Slot(1, "root", (0, 0, 0)),
                Slot(1, target, refills),
                Slot(4, refill, tuple(2 if j == refill else 0 for j in range(3))),
            ))
    model = Model(tuple(paths), 3, ((0,), (1,), (2,)), (2, 2, 2), (1, 1, 1), (0, 0, 0))
    policy = solve(model)
    assert policy is not None
    assert solve(model, integer=True) is None and not enumerate_integer(model)
    augmented = add_reserves(model)
    assert augmented.capacity == (3, 3, 3) and augmented.initial == model.initial
    q, _ = round_policy(policy, model.routes)
    assert solve(augmented, integer=True) is not None and replay(augmented, q)
    print("three-route no-stock augmentation storage gap and one-unit repair confirmed")


def fixed_k_lower():
    for routes in range(2, 9):
        for k in range(1, routes):
            members = tuple(combinations(range(routes), k))
            cap = (ceil(Fraction(k * k, routes)),) * len(members)
            zero = (0,) * len(members)
            paths = ((Slot(k, "fixed", (k,) * len(members)),),)
            model = Model(paths, routes, members, cap, zero, zero)
            key = observations(paths[0])
            f = {key: (Fraction(k, routes),) * routes}
            assert replay(model, f)
            worst = floor(Fraction(k * (routes - k), routes))
            if worst:
                less = (cap[0] + worst - 1,) * len(members)
                assert not enumerate_integer(replace(model, capacity=less))
            enough = (cap[0] + worst,) * len(members)
            assert enumerate_integer(replace(model, capacity=enough))
    print("one-slot lower examples verified across routes 2..8 and every nontrivial membership")


def one_slot_upper():
    random = Random(17_441)
    comparisons = 0
    for routes in range(2, 24):
        for _ in range(100):
            # Fractional parts have common denominator and integer total.
            denom = 31
            numerators = [random.randrange(denom) for _ in range(routes - 1)]
            numerators.append(-sum(numerators) % denom)
            x = tuple(Fraction(n, denom) + random.randrange(4) for n in numerators)
            d = int(sum(x))
            g = bucket(x, d)
            error = top_sums(n - v for n, v in zip(g, x))
            for k in range(1, routes):
                assert error[k] <= Fraction(k * (routes - k), routes)
                comparisons += 1
    print("largest-remainder one-slot control", comparisons, "maximum subset comparisons")


def test_random_inventory():
    random = Random(214_005)
    counts = Counter()
    for model_id in range(300):
        routes = random.randint(2, 6)
        links = random.randint(routes, routes + 4)
        horizon = random.randint(1, 4)
        per_slot_demand = [random.randrange(5) for _ in range(horizon)]
        link_routes = []
        for _ in range(links):
            k = random.randint(1, routes)
            link_routes.append(tuple(sorted(random.sample(range(routes), k))))
        if model_id % 3 == 0:
            link_routes[:routes] = [(j,) for j in range(routes)]
        cap = tuple(random.randrange(1, 9) for _ in range(links))
        initial = tuple(random.randrange((c + 1) // 2, c + 1) for c in cap)
        floors = tuple(random.randrange(0, min(c, 2) + 1) for c in cap)
        paths = []
        for path_id in range(random.randint(1, 4)):
            path = []
            for t, d in enumerate(per_slot_demand):
                receipt = tuple(random.randrange(5) for _ in range(links))
                notice = (path_id % 2, t // 2) if model_id % 2 and t else (0, t // 2)
                path.append(Slot(d, notice, receipt))
            paths.append(tuple(path))
        model = Model(tuple(paths), routes, tuple(link_routes), cap, initial, floors)
        p = solve(model)
        q = solve(model, integer=True)
        assert (q is not None) == enumerate_integer(model)
        assert q is None or p is not None
        counts["inventory LP/MILP/enumeration cases"] += 1
        if p is None:
            continue
        counts["LP feasible"] += 1
        counts["MILP feasible"] += q is not None
        g, _ = round_policy(p, routes)
        counts["trivial rounded feasibility"] += replay(model, g)
        assert replay(add_reserves(model), g)
        counts["guaranteed augmented replay"] += 1
    print("random inventory", dict(counts))


def stress_branching():
    random = Random(847)
    nodes = intervals = 0
    replay_tests = 0
    unaugmented_replay = 0
    for trial in range(120):
        routes = random.randrange(2, 11)
        fractions = {}
        frontier = [()]
        for _ in range(6):
            nxt = []
            for par in frontier:
                for branch in range(random.randrange(1, 3)):
                    d = random.randrange(0, 13)
                    key = par + ((d, branch, None),)
                    weight = [random.randrange(9) for _ in range(routes)]
                    if not any(weight):
                        weight[-1] = 1
                    fractions[key] = tuple(Fraction(d * w, sum(weight)) for w in weight)
                    nxt.append(key)
            frontier = nxt
        g, errors = round_policy(fractions, routes)
        a = bound_table(routes)
        for key in fractions:
            nodes += 1
            for first in range(len(key)):
                change = tuple(e0 - e1 for e0, e1 in zip(errors[key[:first]], errors[key]))
                bounds = tuple(a[routes - k] + (a[k] if first else 0) for k in range(routes + 1))
                assert all(x <= y for x, y in zip(top_sums(change), bounds))
                intervals += 1

        link_routes = tuple(
            tuple(sorted(random.sample(range(routes), random.randrange(1, routes + 1))))
            for _ in range(routes + 1)
        )
        floors = tuple(random.randrange(3) for _ in link_routes)
        paths = tuple(
            tuple(Slot(d, branch, tuple(random.randrange(1, 7) for _ in link_routes))
                  for d, branch, _ in key)
            for key in frontier
        )
        # Determine exact integer RHSs for the known rational policy, then
        # replay the original and rounded witnesses through the stock process.
        capacity = list(floors)
        initial = [0] * len(link_routes)
        for path in paths:
            obs = observations(path)
            debits = [tuple(sum(fractions[obs[:end]][j] for j in members) for members in link_routes)
                      for end in range(1, len(obs) + 1)]
            for link in range(len(link_routes)):
                for first in range(len(path)):
                    for last in range(first, len(path)):
                        required = sum(row[link] for row in debits[first:last + 1]) + floors[link]
                        receipt = sum(slot.receipt[link] for slot in path[first + 1:last + 1])
                        capacity[link] = max(capacity[link], ceil(required - receipt))
                        if first == 0:
                            initial[link] = max(initial[link], ceil(required - receipt - path[0].receipt[link]))
        model = Model(paths, routes, link_routes, tuple(capacity), tuple(initial), floors)
        assert all(s <= c for s, c in zip(initial, capacity))
        assert exact_requirements(model, fractions) == (tuple(capacity), tuple(initial))
        assert replay(model, fractions) and replay(add_reserves(model), g)
        sized_cap, sized_stock = exact_requirements(model, g)
        sized_model = replace(model, capacity=sized_cap, initial=sized_stock)
        assert replay(sized_model, g)
        unaugmented_replay += replay(model, g)
        replay_tests += 1

    print("causal discrepancy", nodes, "nodes", intervals, "all-subset interval bounds")
    print("near-binding fractional policy replay", replay_tests, "original models and certified augmentations",
          unaugmented_replay, "unaugmented rounded")
    print("linear reserve sizing compared with explicit interval enumeration", replay_tests, "models")


if __name__ == "__main__":
    check_bucket()
    check_large_demand()
    closure_counterexample()
    four_route_gap()
    three_route_storage_gap()
    fixed_k_lower()
    one_slot_upper()
    test_random_inventory()
    stress_branching()
