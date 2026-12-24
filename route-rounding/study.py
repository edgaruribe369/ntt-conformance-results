# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Compare model feasibility and verify constructive rounded policies."""
import csv
import sys
from oracle import Model, Slot, observations, replay, solve
from rounding import fitted_buffers, required_buffers, round_policy, top_counts
from workloads import cases


def add(vector, additions):
    return tuple(x + y for x, y in zip(vector, additions))


def run():
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("case", "source", "topology", "routes", "lag", "variant",
                     "nodes", "lp", "milp", "fractional_nodes", "opening",
                     "capacity", "stateless_opening", "stateless_capacity",
                     "opening_bound", "capacity_bound"))
    for case in cases():
        routes = len(case.routes)
        members = tuple(tuple(j for j in range(routes) if mask >> j & 1) for mask in case.masks)
        for lag in (0, 2, 10):
            paths = tuple(tuple(Slot(demand, notice, receipt) for demand, notice, receipt in
                                zip(case.demands, messages, branch))
                          for messages, branch in zip(case.observations(lag), case.receipts))
            model = Model(paths, routes, members, case.capacities, case.initial, (0,) * len(members))
            fractional = solve(model)
            integer = solve(model, integer=True)
            assert fractional is not None or integer is None
            base = (case.case_id, case.source, case.topology, routes, lag)
            if fractional is None:
                assert case.fixed_policy is None
                writer.writerow((*base, "LP vertex", 0, 0, 0, *("",) * 7))
                continue

            keys = sorted(fractional, key=len)
            identifiers = {key: i for i, key in enumerate(keys)}
            parents = [identifiers[key[:-1]] if len(key) > 1 else -1 for key in keys]
            indexes = tuple(tuple(identifiers[observations(path)[:j]] for j in range(1, len(path)+1))
                            for path in paths)
            allocations = [fractional[k] for k in keys]
            variants = [("LP vertex", allocations)]
            if case.fixed_policy is not None:
                fixed = {key: case.fixed_policy[len(key) - 1] for key in keys}
                assert replay(model, fixed)
                mixed = [tuple((x + y) / 2 for x, y in zip(fractional[key], fixed[key])) for key in keys]
                assert replay(model, dict(zip(keys, mixed)))
                variants.append(("LP and fixed mean", mixed))
            for label, targets in variants:
                exact, _, bound = round_policy(parents, targets, case.masks)
                stateless = tuple(top_counts(x, int(sum(x))) for x in targets)

                def certificate(policy):
                    return fitted_buffers(required_buffers(
                        indexes, case.receipts, policy, case.masks, case.capacities, case.initial
                    ), case.capacities, case.initial)

                actual = certificate(exact)
                comparison = certificate(stateless)
                assert all(0 <= x <= y for x, y in zip(actual.opening, bound.opening))
                assert all(0 <= x <= y for x, y in zip(actual.capacity, bound.capacity))
                for policy, reserve in ((exact, actual), (exact, bound), (stateless, comparison)):
                    augmented = Model(paths, routes, members, add(case.capacities, reserve.capacity),
                                      add(case.initial, reserve.opening), model.floor)
                    assert replay(augmented, dict(zip(keys, policy)))
                fractional_nodes = sum(any(x.denominator > 1 for x in alloc) for alloc in targets)
                writer.writerow((*base, label, len(keys), 1, int(integer is not None), fractional_nodes,
                                 sum(actual.opening), sum(actual.capacity), sum(comparison.opening),
                                 sum(comparison.capacity), sum(bound.opening), sum(bound.capacity)))


def summary(path):
    with open(path, newline="") as handle:
        rows = list(csv.DictReader(handle))
    for title, group in (
        ("LP vertex", [r for r in rows if r["variant"] == "LP vertex"]),
        ("LP and fixed mean", [r for r in rows if r["variant"] == "LP and fixed mean"]),
        ("Chen", [r for r in rows if r["source"] == "chen"]),
        ("IrelandQCI", [r for r in rows if r["source"] == "ireland"]),
    ):
        feasible = [r for r in group if r["lp"] == "1"]
        pairs = [(int(r["opening"]) + int(r["capacity"]),
                  int(r["stateless_opening"]) + int(r["stateless_capacity"])) for r in feasible]
        print(title, "cases", len(group), "LP", len(feasible),
              "MILP", sum(r["milp"] == "1" for r in group),
              "fractional witnesses", sum(int(r["fractional_nodes"]) > 0 for r in feasible),
              "unaugmented causal/stateless", sum(x == 0 for x, _ in pairs),
              sum(y == 0 for _, y in pairs))
        print("  causal total excess", sum(x for x, _ in pairs), "stateless", sum(y for _, y in pairs),
              "causal better/equal/worse", sum(x < y for x, y in pairs),
              sum(x == y for x, y in pairs), sum(x > y for x, y in pairs),
              "max causal excess", max((x for x, _ in pairs), default=0))
        if feasible:
            print("  causal opening/capacity", sum(int(r["opening"]) for r in feasible),
                  sum(int(r["capacity"]) for r in feasible), "bound opening/capacity",
                  sum(int(r["opening_bound"]) for r in feasible),
                  sum(int(r["capacity_bound"]) for r in feasible))
    print("Per-source rows combine both constructive policy inputs.")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        run()
    else:
        summary(sys.argv[1])
