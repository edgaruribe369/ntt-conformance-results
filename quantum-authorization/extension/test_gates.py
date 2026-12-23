# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent tick simulator, partitions and all suspension choices."""
import json
from itertools import combinations
from random import Random
from gates import Plan, schedule, capped, best_pause, oracle


def direct(events, u, d, h=None, quiet=None, stop=None):
    calls = [0]
    asleep = h == d
    last = shift = held = longest = i = 0
    t = 0
    forced = stop is not None
    while True:
        if t == events[i]+shift:
            if not any(s+d <= t <= s+u for s in calls):
                if asleep:
                    calls.append(t)
                    if h != d:
                        asleep = False
                if not t < calls[-1]+d <= t+(d if h is None else h):
                    raise ArithmeticError('untimely call')
                while not any(s+d <= t <= s+u for s in calls):
                    t += 1
            wait = t-events[i]-shift
            held += int(wait>0)
            longest = max(wait,longest)
            shift += wait
            last = t
            i += 1
            if i == len(events):
                return Plan(len(calls),shift,held,wait,longest,calls[-1])
        if not asleep and t+d == calls[-1]+u+(h or 0):
            if h is None and not shift and (
                    (forced and len(calls)==stop) or (not forced and t-last>=quiet)):
                asleep = True
            else:
                calls.append(t)
        t += 1


def exhaustive(events, u, d):
    choices = range(len(events))
    for n in range(len(events)+1):
        for cuts in combinations(choices,n):
            blocks = cuts+(len(events),)
            if ((blocks[0]==0 or events[blocks[0]-1]<=u) and
                all(events[j-1] <= events[i]+u-d for i,j in zip(blocks,blocks[1:]))):
                return n+1
    raise ArithmeticError


def check(events,u,d):
    n = exhaustive(events,u,d)
    if n != oracle(events,u,d):
        raise ArithmeticError((events,u,d))
    for h in range(d+1):
        p = schedule(events,u,d,h)
        q = direct(events,u,d,h=h)
        if p != q or p.queries < n or p.longest>h:
            raise ArithmeticError((events,u,d,h,p,q))
        if h==d:
            if p.queries!=n or p.extra!=d*(n-1):
                raise ArithmeticError(p)
        elif not (events[-1]+u-d+h-1)//(u-d+h) <= p.queries <= (events[-1]+u-d-1)//(u-d):
            raise ArithmeticError(p)
    baseline = direct(events,u,d,h=0).queries
    best = min(direct(events,u,d,stop=k).queries for k in range(1,baseline+1))
    if not n<=best<=baseline or best!=best_pause(events,u,d):
        raise ArithmeticError((events,u,d,best))
    for quiet in sorted({0,1,u//2,u,2*u}):
        p = capped(events,u,d,quiet)
        q = direct(events,u,d,quiet=quiet)
        if p!=q or not best<=p.queries<=baseline or p.extra>d:
            raise ArithmeticError((events,u,d,quiet,p,q))
    return d+1, baseline, len({0,1,u//2,u,2*u})


def run():
    small = periodic = pauses = policies = 0
    for d in (1,2,3):
        for u in range(2*d,2*d+5):
            for size in range(1,7):
                for gates in combinations(range(d,12),size):
                    a,b,c=check(gates,u,d)
                    small += 1
                    periodic += a
                    pauses += b
                    policies += c
    rng = Random(871)
    for _ in range(750):
        d = rng.randrange(1,7)
        u = rng.randrange(2*d,2*d+20)
        e = sorted(rng.sample(range(d,130),rng.randrange(1,10)))
        a,b,c=check(e,u,d)
        periodic += a
        pauses += b
        policies += c
    return dict(exhaustive=small, randomized=750, hold_cases=periodic,
                pause_choices=pauses, quiet_controls=policies)


if __name__ == '__main__':
    print(json.dumps(run(),indent=2))
