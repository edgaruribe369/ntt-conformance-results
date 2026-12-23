# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Sharp upper reserve for independently constrained cumulative meter paths."""
from collections import deque
from meter import _inputs


def joint(demand_meter, supply_meter):
    """Each meter is a triple (increment ceilings, lower levels, upper levels).

    Returns (worst reserve, critical interval, demand path, supply path).
    Both paths are cumulative. Dependencies between the meters are excluded.
    """
    n = len(demand_meter[0])
    _, C, a, b = _inputs([0]*n, *demand_meter)
    _, _, low, high = _inputs([0]*n, *supply_meter)
    p = q = prefix = 0
    left = None
    window = deque()
    best = (0,0,0)
    for j in range(n+1):
        # i<p uses the demand meter. i>=p uses the increment ceiling.
        while p < j and a[p]-C[p] > b[j]-C[j]:
            p += 1
        # i<q forces some supply. i>=q permits a flat supply path.
        while q < j and high[q] < low[j]:
            r = q
            while window and high[window[-1]]-C[window[-1]] <= high[r]-C[r]:
                window.pop()
            window.append(r)
            q += 1
        while prefix < min(p,q):
            if left is None or high[prefix]-a[prefix] >= high[left]-a[left]:
                left = prefix
            prefix += 1
        if left is not None:
            best = max(best,(b[j]-low[j]+high[left]-a[left],left,j))
        while window and window[0] < p:
            window.popleft()
        if p < q:
            i = window[0]
            best = max(best,(C[j]-low[j]+high[i]-C[i],i,j))
        elif q < p:
            best = max(best,(b[j]-a[q],q,j))
        i = max(p,q)
        best = max(best,(C[j]-C[i],i,j))
    value,i,j = best
    demand = a[:i+1] + [min(b[t],a[i]+C[t]-C[i]) for t in range(i+1,n+1)]
    supply = high[:i+1] + [max(low[t],high[i]) for t in range(i+1,n+1)]
    return value,(i,j),demand,supply
