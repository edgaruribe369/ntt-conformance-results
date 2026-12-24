# SPDX-License-Identifier: MIT
"""Exact enumeration controls independent of the optimization implementations."""
from itertools import combinations, product
from random import Random
from reserve import (balanced, capped_fill, mixed_closed, mixed_capacity,
                     replicated_reserve, site_capacity, site_reserve, grouped)
from compact import solve_compact


def compositions(total, n):
    if n == 1:
        yield (total,)
    else:
        for a in range(total + 1):
            for v in compositions(total - a, n - 1):
                yield (a,) + v


def outage_survivors(sites, f, g):
    """Independent direct enumeration of surviving sets."""
    n = len(sites)
    unique = sorted(set(sites))
    for removed in combinations(unique, min(f, len(unique))):
        keep = tuple(i for i in range(n) if sites[i] not in removed)
        for devices in combinations(keep, min(g, len(keep))):
            d = set(devices)
            yield tuple(i for i in keep if i not in d)


def brute_capacity(values, sites, f, g):
    return min(sum(values[i] for i in ix) for ix in outage_survivors(sites, f, g))


def symmetry_tests():
    placements = objectives = 0
    for s, m in [(2, 2), (2, 3), (3, 2), (4, 2)]:
        n = s * m
        sites = [i // m for i in range(n)]
        scenarios = {(f, g): list(outage_survivors(sites, f, g))
                     for f in range(s)
                     for g in range((s-f)*m)}
        for total in range(8):
            best = {k: -1 for k in scenarios}
            for x in compositions(total, n):
                placements += 1
                for k, ss in scenarios.items():
                    v = min(sum(x[i] for i in ix) for ix in ss)
                    best[k] = max(best[k], v)
                    objectives += 1
            balanced_x = [z for t in balanced(total, s) for z in balanced(t, m)]
            for (f, g), opt in best.items():
                got = brute_capacity(balanced_x, sites, f, g)
                assert got == opt
                y = mixed_closed(s, m, f, g, opt)
                assert sum(map(sum, y)) <= total
                if opt:
                    flat = sum(y, [])
                    assert brute_capacity(flat, sites, f, g) >= opt
                    previous_total = sum(flat) - 1
                    prev = [z for t in balanced(previous_total, s) for z in balanced(t, m)]
                    assert brute_capacity(prev, sites, f, g) < opt
    print("symmetric placements", placements, "outage objectives", objectives)


def dp_tests(rng):
    cases = 2500
    for _ in range(cases):
        n = rng.randint(1, 10)
        sites = [rng.randrange(rng.randint(1, 5)) for _ in range(n)]
        x = [rng.randrange(65) for _ in range(n)]
        f, g = rng.randrange(5), rng.randrange(6)
        expected = brute_capacity(x, sites, f, g)
        assert mixed_capacity(grouped(x, sites, range(n)), f, g) == expected
    print("heterogeneous DP direct enumeration cases", cases)


def prefixes(v):
    out = [0]
    for item in sorted(v, reverse=True):
        out.append(out[-1] + item)
    return out


def partial_tests(rng):
    allocations = budgets = cases = 0
    for _ in range(500):
        n = rng.randint(1, 6)
        h = rng.randint(1, 8)
        b = [rng.randrange(25) for _ in range(n)]
        cap = [rng.randrange(4) for _ in range(n)]
        f = rng.randrange(n + 1)
        placements = list(product(*(range(c + 1) for c in cap)))
        minima = {}
        for x in placements:
            allocations += 1
            t = sum(x)
            if t not in minima:
                minima[t] = prefixes([v + h * a for v, a in zip(b, capped_fill(b, cap, h, t))])
                budgets += 1
            pre = prefixes([v + h * a for v, a in zip(b, x)])
            assert all(p <= q for p, q in zip(minima[t], pre))
        demand = rng.randrange(sum(b) + h * sum(cap) + 4)
        feasible = [sum(x) for x in placements
                    if brute_capacity([v + h * a for v, a in zip(b, x)], list(range(n)), f, 0)
                    >= demand]
        try:
            chosen = site_reserve(b, cap, h, f, demand)
        except ValueError:
            assert not feasible
        else:
            assert feasible and sum(chosen) == min(feasible)
            assert site_capacity(b, chosen, h, f) >= demand
        cases += 1
    print("partial capacities cases", cases, "allocation checks", allocations,
          "fixed-total budgets", budgets)


def replicated_tests(rng):
    cases = objective = 0
    # Two terminal policy classes with all sites. Enumerate small totals directly.
    for _ in range(60):
        s, f, h = rng.choice([(2,0,2), (2,1,2), (3,1,2), (3,2,2)])
        d1, d2, dr = (rng.randrange(4) for _ in range(3))
        scope = (dr, [(d1, []), (d2, [])])
        rows, reqs = replicated_reserve(scope, s, f, h)
        total = sum(map(sum, rows))
        for k in range(total + 1):
            found = False
            for x in compositions(k, 2*s):
                objective += 1
                a, b = x[:s], x[s:]
                combined = tuple(i+j for i,j in zip(a,b))
                if all(brute_capacity([h*z for z in row], list(range(s)), f, 0) >= d
                       for row,d in [(a,d1),(b,d2),(combined,d1+d2+dr)]):
                    found = True
                    break
            if found:
                assert k == total
                break
        assert found
        for ids, d in reqs:
            totals = [h * sum(rows[i][j] for i in ids) for j in range(s)]
            assert brute_capacity(totals, list(range(s)), f, 0) >= d
        cases += 1
    print("replicated scopes cases", cases, "allocation objective checks", objective)


def compact_tests(rng):
    feasible = impossible = allocations = 0
    for _ in range(45):
        n = rng.randint(2, 7)
        h = rng.randint(1, 5)
        b = [rng.randrange(7) for _ in range(n)]
        cap = [rng.randrange(3) for _ in range(n)]
        sites = [rng.randrange(3) for _ in range(n)]
        cut = rng.randint(1,n-1)
        d1, d2, dr = (rng.randrange(4) for _ in range(3))
        reqs = [(list(range(cut)), d1), (list(range(cut,n)), d2), (list(range(n)), d1+d2+dr)]
        f, g = rng.randrange(3), rng.randrange(3)
        ss = [(list(outage_survivors([sites[i] for i in ix], f, g)), ix, demand)
              for ix, demand in reqs]
        best = None
        for x in product(*(range(c+1) for c in cap)):
            allocations += 1
            v = [a+h*z for a,z in zip(b,x)]
            if all(min(sum(v[ix[i]] for i in surv) for surv in survs) >= demand
                   for survs,ix,demand in ss):
                if best is None or sum(x) < best:
                    best = sum(x)
        result, _, _ = solve_compact(b, cap, h, sites, reqs, f, g)
        if best is None:
            assert result is None
            impossible += 1
        else:
            assert result is not None and sum(result) == best
            feasible += 1
    print("compact MILP versus direct enumeration", feasible, "feasible", impossible,
          "infeasible;", allocations, "candidate allocations")


if __name__ == "__main__":
    rng = Random(240424)
    symmetry_tests()
    dp_tests(rng)
    partial_tests(rng)
    replicated_tests(rng)
    compact_tests(rng)
