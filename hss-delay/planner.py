# SPDX-License-Identifier: MIT
"""Offline planning of fresh HSS subordinate roots and future holdbacks."""
from math import ceil


def ceildiv(a, b):
    return -(-a // b)


# Exact two-budget loss recurrence adapted from the preceding HSS-Domains paper.
def surviving(capacity, sites, indices, f, g):
    groups = {}
    for i in indices:
        groups.setdefault(sites[i], []).append(capacity[i])
    f = min(f, len(groups))
    g = min(g, sum(map(len, groups.values())))
    dp = [[0] * (g + 1) for _ in range(f + 1)]
    total = 0
    for group in groups.values():
        prefix = [0]
        for c in sorted(group, reverse=True):
            prefix.append(prefix[-1] + c)
        total += prefix[-1]
        nxt = [[0] * (g + 1) for _ in range(f + 1)]
        for a in range(f + 1):
            for b in range(g + 1):
                nxt[a][b] = max(dp[a][b-k] + prefix[k]
                                for k in range(min(b, len(group)) + 1))
                if a:
                    nxt[a][b] = max(nxt[a][b], dp[a-1][b] + prefix[-1])
        dp = nxt
    return total - dp[f][g]


def future_ok(cap, sites, requirements, f, g):
    return all(c >= 0 for c in cap) and all(
        surviving(cap, sites, idx, f, g) >= demand for idx, demand in requirements)


def trim_holdback(cap, sites, requirements, f, g):
    """Inclusionwise-minimal late inventory within fixed initial capacities.

    A planning vector only: unused capacity not designated as holdback may
    serve early jobs. No signing state is physically discarded or restored.
    """
    r = list(cap)
    if not future_ok(r, sites, requirements, f, g):
        raise ValueError("initial inventory cannot meet late requirements")
    for i, old in enumerate(r):
        lo, hi = -1, old
        while hi-lo > 1:
            mid = (lo+hi)//2
            r[i] = mid
            if future_ok(r, sites, requirements, f, g):
                hi = mid
            else:
                lo = mid
        r[i] = hi
    assert future_ok(r, sites, requirements, f, g)
    for i,v in enumerate(r):
        if v:
            r[i] -= 1
            assert not future_ok(r, sites, requirements, f, g)
            r[i] += 1
    return r


def flat_immediate(n, f, h, demand):
    """Minimum fresh roots in single scope, outage disclosed first."""
    if min(n,h) <= 0 or min(f,demand) < 0 or f >= n:
        raise ValueError("invalid size or survivability parameter")
    if not demand:
        return 0
    r = ceildiv(demand,h)
    return r + f*ceildiv(r,n-f)


def flat_holdback(n, f, h, demand, trees):
    """Minimum late holdback in message positions, given a fixed root count.

    A component is a module (individual-only failures) or an entire pooled
    site (site-only failures). All trees have equal leaf capacity h.
    """
    minimum = flat_immediate(n,f,h,demand)
    if trees < minimum:
        raise ValueError("insufficient root count")
    if not demand:
        x = [trees] + [0]*(n-1)
        return x,[0]*n
    m = n-f
    k = ceildiv(demand, m*h)
    a = m*(k-1)
    p = min(m,trees-f*k-a)
    rem = demand-a*h
    assert p > 0 and rem > 0
    q = (k-1)*h+ceildiv(rem,p)
    res = [q]*f + [(k-1)*h]*m
    x = [k]*f + [k-1]*m
    for j in range(p):
        plus = min(q-(k-1)*h,rem)
        res[f+j] += plus
        rem -= plus
        x[f+j] += 1
    assert rem == 0 and sum(x) <= trees
    x[0] += trees-sum(x)
    assert sum(res)==demand+f*q
    assert all(v<=h*u for v,u in zip(res,x))
    assert sum(sorted(res)[:m])>=demand
    return x,res


def flat_delayed(n,f,h,early,late):
    """Exact minimum roots before early unrestricted signatures then f losses."""
    if early < 0:
        raise ValueError("negative early demand")
    minimum = flat_immediate(n,f,h,late)
    lo, hi = minimum-1, minimum+ceildiv(early,h)
    def feasible(t):
        x,r = flat_holdback(n,f,h,late,t)
        return h*sum(x)-sum(r) >= early
    assert feasible(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if feasible(mid):
            hi=mid
        else:
            lo=mid
    x,r=flat_holdback(n,f,h,late,hi)
    rem=early
    y=[]
    for a,z in zip(x,r):
        spend=min(rem,h*a-z)
        y.append(spend)
        rem-=spend
    assert not rem
    return x,y,[h*a-b for a,b in zip(x,y)]


def price_bound(t, f, g):
    """Worst-case additional roots over immediate solution, unbounded caps."""
    if min(t,f,g)<0:
        raise ValueError("negative count or loss budget")
    beta=(f+1)*(g+1)
    return max(0,ceildiv((beta-1)*t,beta)-f-g)


def augment_immediate(x, h, sites, late_requirements, early, f, g):
    """Construct a delayed plan from an immediate one; early jobs unrestricted."""
    n=len(x)
    r=trim_holdback([h*a for a in x],sites,late_requirements,f,g)
    cap=[h*a for a in x]
    rem=max(0,early-sum(a-b for a,b in zip(cap,r)))
    extra=ceildiv(rem,h)
    new=list(x)
    new[0]+=extra
    rem=early
    y=[]
    for a,b in zip(new,r):
        spend=min(rem,h*a-b)
        rem-=spend
        y.append(spend)
    assert rem==0
    rest=[h*a-b for a,b in zip(new,y)]
    assert future_ok(rest,sites,late_requirements,f,g)
    return new,y,rest


def gap_family(k, f, g, h):
    """Synthetic tight asymptotic price family; each class has separate sites."""
    if k<1 or h<1 or min(f,g)<0:
        raise ValueError("invalid synthetic family")
    beta=(f+1)*(g+1)
    n=k*beta
    sites=[i//(g+1) for i in range(n)]
    req=[(list(range(j*beta,(j+1)*beta)),h) for j in range(k)]
    late=k*h
    req.append((list(range(n)),late))
    early=(k-1)*(beta-1)*h
    immediate=[1]*n
    immediate_req=req[:-1]+[(list(range(n)),late+early)]
    assert future_ok([h]*n,sites,immediate_req,f,g)
    augmented,y,r=augment_immediate(immediate,h,sites,req,early,f,g)
    assert sum(augmented)==k*beta+(k-1)*(beta-1)
    return dict(sites=sites,late_requirements=req,early=early,late=late,
                immediate=immediate,delayed=augmented,early_assignments=y,
                residual=r)
