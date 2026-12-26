"""Two short witnesses for the count bound, plus optional exact completion."""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from collections import deque
from itertools import combinations
from reserve import certificate, simplify, split


def edges(core, extra, reduced, t):
    """A path 0 -> n lower bounds the number of prepared core jobs."""
    result = [(i, i + 1, 0) for i in range(len(core))]
    result += [(i + 1, i, -1) for i in range(len(core))]
    for row, need in reduced.items():
        positions = [j for j, job in enumerate(core) if job in row]
        left, end = (min(positions), max(positions) + 1) if positions else (0, 0)
        assert end - left == len(positions)
        quota = need - min(t, len(row.intersection(extra)))
        if quota > end - left:
            return {"impossible": [left, end, quota]}
        if quota > 0:
            result.append((left, end, quota))
    return result


def witness(core, extra, reduced, t):
    graph = edges(core, extra, reduced, t)
    if isinstance(graph, dict):
        return graph
    n = len(core)
    values = [0] * (n + 1)
    for _ in range(n):
        for a, b, weight in graph:
            values[b] = max(values[b], values[a] + weight)
    tight = [[] for _ in values]
    for a, b, weight in graph:
        if values[a] + weight == values[b]:
            tight[a].append((b, weight))
    parents = {0: None}
    queue = deque([0])
    while queue:
        a = queue.popleft()
        for b, weight in tight[a]:
            if b not in parents:
                parents[b] = (a, weight)
                queue.append(b)
    path = []
    while n:
        previous, weight = parents[n]
        path.append([previous, n, weight])
        n = previous
    return {"path": path[::-1]}


def pack(rows, order, report):
    _, reduced = simplify(rows)
    core, extra = split(reduced, order)
    t = report["threshold"]
    proof = {"core": core, "extra": extra, "floor": witness(core, extra, reduced, len(extra))}
    if t:
        proof["previous"] = witness(core, extra, reduced, t - 1)
    return proof


def verify(rows, order, report, proof):
    """Check with the original rows, without running the optimization algorithm."""
    fixed, reduced = simplify(rows)
    chosen = set(report["plan"])
    assert chosen <= set(order) and len(chosen) == report["upper"]
    assert all(len(chosen & row) >= q for row, q in rows.items())
    core, extra = split(reduced, order)
    assert proof["core"] == core and proof["extra"] == extra
    t = report["threshold"]
    assert 0 <= t <= len(extra)
    base = report["lower"] - len(fixed) - t
    core_selection = chosen.intersection(core)
    assert len(core_selection) == base == report["core_cost"]
    assert all(len(core_selection & row) + min(t, len(row.intersection(extra))) >= q
               for row, q in reduced.items())

    def check_path(item, credit, target):
        graph = edges(core, extra, reduced, credit)
        if isinstance(graph, dict):
            assert graph == item
            return
        allowed = set(graph)
        location = value = 0
        for a, b, weight in item["path"]:
            assert a == location and (a, b, weight) in allowed
            value += weight
            location = b
        assert location == len(core) and value >= target

    check_path(proof["floor"], len(extra), base)
    if t:
        check_path(proof["previous"], t - 1, base + 1)
    assert report["upper"] >= report["lower"]


def finish(rows, order, report):
    """Enumerate exception subsets only when the short proof leaves a gap."""
    if report["lower"] == report["upper"]:
        return report["plan"], 0
    fixed, reduced = simplify(rows)
    core, extra = split(reduced, order)
    best = report["plan"]
    visits = 0
    for t in range(len(extra) + 1):
        if len(fixed) + t + report["core_cost"] >= len(best):
            break
        for paid in combinations(extra, t):
            visits += 1
            conditional = {}
            for row, need in reduced.items():
                required = need - len(row.intersection(paid))
                support = row.intersection(core)
                if required > len(support):
                    break
                if required > 0:
                    conditional[support] = max(required, conditional.get(support, 0))
            else:
                result = certificate(conditional, core)
                assert result["exceptions"] == 0
                proposal = sorted(fixed.union(paid, result["plan"]))
                assert all(len(row.intersection(proposal)) >= q for row, q in rows.items())
                if len(proposal) < len(best):
                    best = proposal
                if len(best) == report["lower"]:
                    return best, visits
    return best, visits
