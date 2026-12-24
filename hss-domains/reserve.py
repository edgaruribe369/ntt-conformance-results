# SPDX-License-Identifier: MIT
"""Defensive offline reserve sizing for independently authorized HSS subtrees."""

def ceildiv(a, b):
    return -(-a // b)


def balanced(total, n):
    q, r = divmod(total, n)
    return [q + (i < r) for i in range(n)]


def mixed_closed(sites, modules, f, g, required):
    """Minimum fresh equal-capacity subordinate roots; identical sites/modules."""
    if min(sites, modules) <= 0 or min(f, g, required) < 0:
        raise ValueError("invalid sizes or budgets")
    if not required:
        return [[0] * modules for _ in range(sites)]
    survivors = (sites - f) * modules - g
    if f >= sites or survivors <= 0:
        raise ValueError("no guaranteed surviving module")
    q, r = divmod(required, survivors)
    total = q * sites * modules
    if r:
        u = g + r
        total += u + f * ceildiv(u, sites - f)
    return [balanced(t, modules) for t in balanced(total, sites)]


def mixed_capacity(matrix, f, g):
    """Exact surviving capacity under loss of <=f sites and <=g other devices.

    Dynamic programming over prefix of sites and two loss budgets. Site sizes
    and integer capacities may differ. This uses no device-outage enumeration.
    """
    if min(f, g) < 0 or any(c < 0 for row in matrix for c in row):
        raise ValueError("negative capacity or budget")
    f = min(f, len(matrix))
    g = min(g, sum(map(len, matrix)))
    dp = [[0] * (g + 1) for _ in range(f + 1)]
    total = 0
    for row in matrix:
        prefix = [0]
        for c in sorted(row, reverse=True):
            prefix.append(prefix[-1] + c)
        total += prefix[-1]
        nxt = [[0] * (g + 1) for _ in range(f + 1)]
        for a in range(f + 1):
            for b in range(g + 1):
                nxt[a][b] = max(dp[a][b - k] + prefix[k]
                                for k in range(min(b, len(row)) + 1))
                if a:
                    nxt[a][b] = max(nxt[a][b], dp[a - 1][b] + prefix[-1])
        dp = nxt
    return total - dp[f][g]


def capped_fill(initial, caps, h, count):
    """Least-majorized residual vector after count equal-sized new roots.

    kth endpoint selection across capped arithmetic progressions, with
    deterministic tie breaking. Returns counts of new roots per component.
    """
    if not initial or len(initial) != len(caps) or h <= 0:
        raise ValueError("invalid vector lengths or height quantum")
    if any(a < 0 for a in initial + caps) or count < 0 or count > sum(caps):
        raise ValueError("invalid initial capacities, caps, or target")
    if not count:
        return [0] * len(initial)

    def counts(t):
        return [min(u, max(0, (t - b) // h)) for b, u in zip(initial, caps)]

    lo, hi = min(initial), max(b + h * u for b, u in zip(initial, caps))
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if sum(counts(mid)) >= count:
            hi = mid
        else:
            lo = mid
    x = counts(hi - 1)
    rem = count - sum(x)
    for i, b in enumerate(initial):
        if rem and x[i] < caps[i] and b + h * (x[i] + 1) == hi:
            x[i] += 1
            rem -= 1
    if rem != 0 or sum(x) != count:
        raise AssertionError("endpoint selection inconsistent")
    return x


def site_capacity(initial, x, h, f):
    values = [b + h * a for b, a in zip(initial, x)]
    return sum(sorted(values)[:max(0, len(values) - f)])


def site_reserve(initial, caps, h, f, demand):
    """Exact minimum new roots, arbitrary initial site capacities and caps."""
    if min(f, demand) < 0:
        raise ValueError("negative budget or demand")
    # Validation for all inputs, even when no new capacity is needed.
    zero = capped_fill(initial, caps, h, 0)
    if site_capacity(initial, zero, h, f) >= demand:
        return zero
    if site_capacity(initial, caps, h, f) < demand:
        raise ValueError("site caps cannot meet outage contract")
    lo, hi = 0, sum(caps)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        x = capped_fill(initial, caps, h, mid)
        if site_capacity(initial, x, h, f) >= demand:
            hi = mid
        else:
            lo = mid
    return capped_fill(initial, caps, h, hi)


def site_tau(sites, f, required):
    if required == 0:
        return 0
    if sites <= f:
        raise ValueError("no guaranteed surviving site")
    return required + f * ceildiv(required, sites - f)


def replicated_reserve(scope, sites, f, h):
    """Laminar scopes, each terminal scope has a module in EVERY site.

    scope=(local demand in message positions, list of child scopes).
    Return list of terminal rows (new root counts at each site) and subtree
    requirements (row indices, cumulative message positions).
    """
    if sites <= 0 or f < 0 or h <= 0:
        raise ValueError("invalid parameters")

    def walk(node):
        demand, kids = node
        if demand < 0:
            raise ValueError("negative demand")
        rows = []
        reqs = []
        totals = [0] * sites
        cumulative = demand
        for kid in kids:
            child, creqs, cd = walk(kid)
            ct = [sum(row[j] for row in child) for j in range(sites)]
            # Move the largest child components to the lowest aggregate sites;
            # the site permutation is legitimate since each leaf has all sites.
            order = sorted(range(sites), key=lambda j: (totals[j], j))
            perm = sorted(range(sites), key=lambda j: (-ct[j], j))
            mapped = []
            for row in child:
                new = [0] * sites
                for to, fr in zip(order, perm):
                    new[to] = row[fr]
                mapped.append(new)
            base = len(rows)
            rows.extend(mapped)
            reqs.extend((tuple(base + i for i in ids), r) for ids, r in creqs)
            for to, fr in zip(order, perm):
                totals[to] += ct[fr]
            cumulative += cd
        if not rows:
            rows = [[0] * sites]
        assert max(totals) - min(totals) <= 1
        target = max(sum(totals), site_tau(sites, f, ceildiv(cumulative, h)))
        extra = target - sum(totals)
        common, rem = divmod(extra, sites)
        order = sorted(range(sites), key=lambda j: (totals[j], j))
        for k, j in enumerate(order):
            rows[0][j] += common + (k < rem)
            totals[j] += common + (k < rem)
        assert max(totals) - min(totals) <= 1
        reqs.append((tuple(range(len(rows))), cumulative))
        return rows, reqs, cumulative

    rows, reqs, _ = walk(scope)
    return rows, reqs


def grouped(vector, site_ids, indices):
    groups = {}
    for i in indices:
        groups.setdefault(site_ids[i], []).append(vector[i])
    return list(groups.values())


def check_reserve(initial, x, h, site_ids, requirements, f, g):
    vector = [b + h * a for b, a in zip(initial, x)]
    return all(mixed_capacity(grouped(vector, site_ids, ids), f, g) >= d
               for ids, d in requirements)
