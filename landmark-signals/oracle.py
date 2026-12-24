# SPDX-License-Identifier: MIT
"""Independent reference formulations. No compression of timestamp choices."""
from itertools import product
from math import prod


def flat_groups(root):
    # Independently expand a hierarchy into sets of leaf CA names.
    data = []
    cas = {}
    def visit(node):
        if node.ca is not None:
            ca = node.ca
            cas[ca.name] = ca
            ids = {ca.name}
        else:
            ids = set().union(*(visit(child) for child in node.children))
        data.append((node, ids))
        return ids
    visit(root)
    return data, cas


def cost(prefix, tick=None):
    # Independent base-128 length calculation by repeated division.
    n = 1
    for x in prefix + (() if tick is None else (tick,)):
        n += 1
        while x >= 128:
            x //= 128
            n += 1
    return n if n <= 33 else None


def covers(ca, now, tick):
    return [(i,lm) for i,lm in enumerate(ca.landmarks)
            if lm.activation <= tick <= now < lm.expiry]


def expanded_options(root, now, events=False):
    """Enumerate all safe, encodable integer timestamps; direct set expansion."""
    groups, cas = flat_groups(root)
    options = []
    for node, ca_names in groups:
        rows = [(None, 0, frozenset(), frozenset())]
        upper = min(cas[name].complete for name in ca_names)
        if events:
            # Enumerate the first tick of every interval with a constant
            # expanded membership and integer encoding cost. This is an
            # independent event-based construction, not the planner's
            # latest-safe timestamp in each cost class.
            ticks={0}
            for name in ca_names:
                ticks.update(lm.activation for lm in cas[name].landmarks
                             if lm.activation<=now<lm.expiry)
            boundary=128
            while boundary<=upper:
                ticks.add(boundary)
                boundary*=128
            ts=sorted(t for t in ticks if 0<=t<=upper)
        else:
            ts=range(upper+1)
        for t in ts:
            c = cost(node.prefix,t)
            if c is None:
                continue
            selected = []
            safe = True
            for name in ca_names:
                ca = cas[name]
                lm = covers(ca, now,t)
                if any(not x.held for i,x in lm):
                    safe = False
                    break
                selected.extend((name,i) for i,_ in lm)
            if safe:
                rows.append((t,c,frozenset(selected),frozenset(ca_names)))
        options.append(rows)
    weights = {(name,i):lm.weight for name,ca in cas.items()
               for i,lm in enumerate(ca.landmarks) if lm.activation<=now<lm.expiry}
    return options, weights, frozenset(cas)


def brute(root, now, budget, limit=10_000_000):
    options, weights, ca_names = expanded_options(root, now)
    choices = prod(len(rows) for rows in options)
    if choices > limit:
        raise ValueError(f"brute oracle would need {choices} combinations")
    fallback = cost(root.prefix)
    exact = {}
    considered = 0
    for selected in product(*options):
        used = sum(row[1] for row in selected)
        full = frozenset().union(*(row[3] for row in selected)) == ca_names
        if not full:
            used += fallback
        if used > budget:
            continue
        covered = frozenset().union(*(row[2] for row in selected))
        v = sum(weights[j] for j in covered)
        exact[used] = max(exact.get(used, -1), v)
        considered += 1
    f = {}
    v = -1
    for k in range(budget+1):
        v = max(v, exact.get(k, -1))
        if v >= 0:
            f[k] = v
    return f, choices, considered


def milp_oracle(root, now, budget, compress_by_expansion=False, events=False):
    """Integer coverage formulation with independent explicit group semantics.

    Full enumeration is feasible at modest ticks. At larger ticks, discard
    repeated (cost, exact expanded set) rows only, keeping no cutoff-based
    candidate logic. At high ticks, events=True uses all distinct expansion
    and byte-cost change points instead of each integer tick. Neither
    variant relies on the tree recurrence.
    """
    import numpy as np
    from scipy.optimize import milp, Bounds, LinearConstraint
    from scipy.sparse import lil_matrix
    choices, weights, ca_names = expanded_options(root, now, events=events)
    all_opts = []
    owner = []
    for i, rows in enumerate(choices):
        seen = set()
        for row in rows[1:]:
            key = row[1:]
            if compress_by_expansion and key in seen:
                continue
            seen.add(key)
            all_opts.append(row)
            owner.append(i)
    # x for selected groups, z for fallback, y for covered active records.
    m = len(all_opts)
    record = list(weights)
    k = len(record)
    obj = np.zeros(m+1+k)
    obj[m+1:] = -np.asarray([weights[r] for r in record],dtype=float)
    lhs = lil_matrix((1+len(ca_names)+len(choices)+k, m+1+k), dtype=float)
    lo = np.full(lhs.shape[0], -np.inf)
    hi = np.full(lhs.shape[0], np.inf)
    for j,row in enumerate(all_opts):
        lhs[0,j] = row[1]
    lhs[0,m] = cost(root.prefix)
    hi[0] = budget
    i = 1
    for name in sorted(ca_names):
        for j,row in enumerate(all_opts):
            if name in row[3]:
                lhs[i,j] = 1
        lhs[i,m] = 1
        lo[i] = 1
        i += 1
    for g in range(len(choices)):
        for j,own in enumerate(owner):
            if own == g:
                lhs[i,j] = 1
        hi[i] = 1
        i += 1
    for l, r in enumerate(record):
        for j,row in enumerate(all_opts):
            if r in row[2]:
                lhs[i,j] = -1
        lhs[i,m+1+l] = 1
        hi[i] = 0
        i += 1
    res = milp(obj, integrality=np.ones(m+1+k), bounds=Bounds(0,1),
               constraints=LinearConstraint(lhs.tocsr(),lo,hi),
               options={"mip_rel_gap":0.0})
    if res.status == 2:
        return None
    if res.status != 0:
        raise RuntimeError(res.message)
    value = int(round(-res.fun))
    # Objective arithmetic remains integer in these moderate test instances.
    assert abs(value+res.fun)<1e-4
    return value
