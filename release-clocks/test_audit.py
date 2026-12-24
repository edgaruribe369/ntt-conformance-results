# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent finite comparisons against literal enumeration on a finer clock."""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
import json
import random
from audit import audit


def candidates(side):
    # Enumerate half-ticks even when windows have only integer endpoints.
    bins = [range(2*l,2*h+1) for l,h,_ in side[1]]
    return [xs for xs in product(*bins) if tuple(sorted(xs))==xs]


def inventory(side, ts, n):
    first, events = side
    out = []
    k = 0
    for tick in range(2*n):
        while k < len(ts) and ts[k] <= tick:
            first = events[k][2]
            k += 1
        out.append(first)
    return out


def brute(a,b,n,metric=None):
    fun = metric or (lambda x,y: (x ^ y).bit_count())
    sides=(a,b)
    samples = [[(ts,inventory(side,ts,n)) for ts in candidates(side)] for side in sides]
    try:
        sol = audit(a,b,0,n,metric)
    except ValueError:
        if all(samples):
            raise
        return None
    assert all(samples)
    profiles = [[{} for _ in side[1]] for side in sides]
    vals = set()
    for (x,u),(y,v) in product(*samples):
        tot = sum(fun(i,j) for i,j in zip(u,v))
        vals.add(tot)
        for ts,side in zip((x,y),profiles):
            for tick,table in zip(ts,side):
                table.setdefault(tick,set()).add(tot)
    for key,goal in (("min",min(vals)),("max",max(vals))):
        assert 2*sol[key] == goal
        x,y = [[2*t for t in ts] for ts in sol[key+"_times"]]
        assert tuple(x) in candidates(a) and tuple(y) in candidates(b)
        assert sum(fun(i,j) for i,j in zip(inventory(a,x,n),inventory(b,y,n)))==goal
    knots = sorted({0,n}|{k for s in sides for l,r,_ in s[1] for k in (l,r)})
    checked=0
    for z,key in enumerate(('left','right')):
        assert len(sol[key]) == len(profiles[z])
        for i,table in enumerate(profiles[z]):
            assert 2*sol["residual"][z][i] == max(max(v)-min(v) for v in table.values())
            assert [[t,2*lo,2*hi] for t,lo,hi in sol[key][i]] == [
                [t,min(table[2*t]),max(table[2*t])] for t in knots if 2*t in table]
            for t,vs in table.items():
                if not t%2 and t//2 in knots:
                    continue
                l=max(2*w for w in knots if 2*w<t)
                r=min(2*w for w in knots if 2*w>t)
                assert min(vs)*(r-l) >= min(table[l])*(r-t)+min(table[r])*(t-l)
                assert max(vs)*(r-l) <= max(table[l])*(r-t)+max(table[r])*(t-l)
                checked+=1
    return len(samples[0])*len(samples[1]),checked


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    intervals=list(combinations_with_replacement(range(4),2))
    exhaust=invalid=pairs=interiors=nonbinary=0
    for w,x,y,z in product(intervals,repeat=4):
        r=brute((0,[(*w,1),(*x,0)]),(0,[(*y,1),(*z,0)]),3)
        if r is None:
            invalid += 1
            continue
        count,q=r
        exhaust += 1
        pairs += count
        interiors += q
    rng=random.Random(230003)
    def side():
        s=[(rng.choice(intervals),rng.randrange(8)) for _ in range(rng.randrange(4))]
        return (rng.randrange(8),[(x,y,v) for (x,y),v in sorted(s)])
    def asym(x,y):
        return F(2*(x & ~y).bit_count()-(y & ~x).bit_count(),3)
    for j in range(400):
        count,q=brute(side(),side(),3,asym if j%2 else None)
        pairs+=count
        interiors+=q
        nonbinary+=1
    a=(set(),[(0,2,{1}),(0,4,set()),(0,5,{1})])
    b=(set(),[(2,2,{1})])
    ex=audit(a,b,0,5)
    assert ex['left'][1]==[[0,0,3],[2,0,5],[4,0,3]]
    assert ex['residual']==[[5,5,4],[5]]
    return dict(binary_feasible=exhaust,binary_infeasible=invalid,
                additional_three_bit=nonbinary,schedule_pairs=pairs,
                conditional_interior_ranges=interiors,example=ex)


if __name__ == '__main__':
    print(json.dumps(main(),indent=2))
