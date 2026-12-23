# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""One serial controller. One initial query. No predictions. All time in us."""
from bisect import bisect_right
from dataclasses import dataclass
from itertools import groupby
import json
from pathlib import Path
import sys


@dataclass(frozen=True)
class Plan:
    queries: int
    extra: int
    held: int
    final_hold: int
    longest: int
    last_issue: int


def schedule(gates, lifetime, delay, hold):
    """gates are relative to creation, with final response last.

    lifetime = policy age cap minus staleness at evaluation.
    A final gate at a periodic launch instant ends the request before that
    launch. If a new query already began, count it even if it is unused.
    """
    u, d, h = lifetime, delay, hold
    if not (0 < 2*d <= u and 0 <= h <= d and gates and gates[0] >= d):
        raise ValueError("check start lead, policy lifetime and hold bounds")
    shift = held = longest = issued = previous = 0
    count = 1
    for e in gates:
        if e <= previous:
            raise ValueError("gate times must increase")
        previous = e
        t = e + shift
        if h == d:
            if t > issued + u:
                issued = t
                count += 1
            wait = max(0, issued + d - t)
        else:
            period = u - d + h
            # Most recent check already available at this readiness time.
            latest = (t-d)//period * period
            wait = 0 if t <= latest + u else latest + period + d - t
        if not 0 <= wait <= h:
            raise ArithmeticError('hold bound failed')
        shift += wait
        held += int(wait > 0)
        longest = max(longest, wait)
    if h < d:
        count = (e+shift+period-1)//period
        issued = (count-1)*period
    return Plan(count, shift, held, wait, longest, issued)


def capped(gates, lifetime, delay, quiet):
    """At a renewal deadline, optionally suspend until the next uncovered gate."""
    u, d = lifetime, delay
    if not (0 < 2*d <= u and quiet >= 0 and gates and gates[0] >= d):
        raise ValueError("check start lead, policy lifetime, quiet threshold")
    last = issue = shift = 0
    count = 1
    sleeping = False
    for e in gates:
        t = e + shift
        if t <= last:
            raise ValueError("gates must increase")
        while not sleeping and issue + u - d < t:
            due = issue + u - d
            if not shift and due - last >= quiet:
                sleeping = True
            else:
                issue = due
                count += 1
        wait = 0
        if t > issue + u:
            if not sleeping or shift:
                raise ArithmeticError("unexpected delayed gate")
            sleeping = False
            count += 1
            issue, shift, wait = t, d, d
        latest_ready = issue if issue+d <= t+wait else issue-(u-d)
        if not (0 <= latest_ready and latest_ready+d <= t+wait <= latest_ready+u):
            raise ArithmeticError("missing usable check")
        last = t + wait
    return Plan(count, shift, int(shift>0), wait, shift, issue)


def best_pause(gates, lifetime, delay):
    """Hindsight minimum if allowed to skip periodic queries once and restart lazily."""
    d = delay
    p = lifetime-d
    finish = gates[-1]
    normal = (finish+p-1)//p
    best = normal
    for k in range(1,normal):
        j = bisect_right(gates,k*p+d)
        tail = 0 if j == len(gates) else (finish+d-gates[j]+p-1)//p
        best = min(best, k+tail)
    return best


def compare_pauses(traces, lifetime, delay):
    best = [best_pause(x,lifetime,delay) for x in traces]
    baseline = [(x[-1]+lifetime-delay-1)//(lifetime-delay) for x in traces]
    cases = []
    for quiet in (0, 5000, 10000, 15000, 20000, 40000, 100000):
        plans = [capped(x,lifetime,delay,quiet) for x in traces]
        if any(not (k<=p.queries<=n and p.extra<=delay)
               for k,p,n in zip(best,plans,baseline)):
            raise ArithmeticError('suspension comparison failed')
        cases.append(dict(quiet=quiet, queries=sum(p.queries for p in plans),
                          affected_requests=sum(p.held for p in plans),
                          held_final=sum(p.final_hold>0 for p in plans),
                          total_wait=sum(p.extra for p in plans)))
    return dict(continuous=sum(baseline), oracle_pause=sum(best), policies=cases)


def oracle(gates, lifetime, delay):
    """Minimum possible query count in hindsight with first query at zero."""
    count = 1
    end = lifetime
    for e in gates:
        if e > end:
            count += 1
            end = e + lifetime - delay
    return count


def summarize(traces, lifetime, delay, hold):
    d, u, h = delay, lifetime, hold
    period = u - d + h
    lo = count = wait = held = finals = max_hold = max_total = extra = 0
    delays = []
    for gates in traces:
        p = schedule(gates, u, d, h)
        n = oracle(gates, u, d)
        if h < d:
            lower = max(n, (gates[-1] + period - 1)//period)
            upper = (gates[-1] + u - d - 1)//(u-d)
            if not n <= lower <= p.queries <= upper:
                raise ArithmeticError('proactive coverage bound failed')
        else:
            lower = n
            if p.queries != n or p.extra != d*(n-1):
                raise ArithmeticError('demand bound failed')
        lo += lower
        count += p.queries
        wait += p.extra
        held += p.held
        finals += int(p.final_hold > 0)
        max_hold = max(max_hold, p.longest)
        max_total = max(max_total, p.extra)
        delays.append(p.extra)
        extra += int(p.extra > 0)
    delays.sort()
    return dict(hold=h, lower=lo, queries=count, held=held, held_final=finals,
                affected_requests=extra, total_wait=wait, max_hold=max_hold,
                p99_added=delays[(99*len(delays)-1)//100], max_added=max_total)


def replay(path):
    # Public parent module pins the original archive and CSV fingerprints.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from link_trace import requests
    rows = requests(path)
    traces = [[s-row.created for s,_ in row.commands] + [row.ok-row.created] for row in rows]
    quiet = min(y.created-x.ok for x,y in zip(rows,rows[1:]))
    lead = min(x[0] for x in traces)
    result = dict(unit='microseconds', requests=len(rows), gates=sum(map(len,traces)),
                  duration=sum(x[-1] for x in traces), min_lead=lead, min_idle=quiet,
                  primary=[], sensitivity=[], by_run=[], no_long_requests=[])
    if quiet < 250 or lead < 250 or not all(r.commands[-1][1]==r.ok for r in rows):
        raise ValueError('replay requires different parameters')
    for h in (0, 50, 125, 200, 249, 250):
        result['primary'].append(summarize(traces,20000,250,h))
    for d in (50,125,250):
        for b in (0,1000,5000,10000,15000):
            u = 20000-b
            result['sensitivity'].append(dict(delay=d, staleness=b,
                      continuous=summarize(traces,u,d,0)['queries'],
                      subdelay_lower=sum(max(oracle(x,u,d),x[-1]//u+1) for x in traces),
                      demand=summarize(traces,u,d,d)))
    for run, block in groupby(zip(rows,traces),key=lambda x:x[0].run):
        local = [x[1] for x in block]
        result['by_run'].append(dict(run=run, requests=len(local),
                                     subdelay_lower=sum(max(oracle(x,20000,250),x[-1]//20000+1) for x in local),
                                     demand=summarize(local,20000,250,250)['queries'],
                                     continuous=sum((x[-1]+19749)//19750 for x in local),
                                     pause_20ms=sum(capped(x,20000,250,20000).queries for x in local)))
    short = [x for x in traces if x[-1]<=10000000]
    result['no_long_requests'] = dict(requests=len(short),
                    subdelay_lower=sum(max(oracle(x,20000,250),x[-1]//20000+1) for x in short),
                    continuous=summarize(short,20000,250,0),
                    demand=summarize(short,20000,250,250))
    result['single_pause'] = compare_pauses(traces,20000,250)
    result['no_long_requests']['single_pause'] = compare_pauses(short,20000,250)
    return result


if __name__=='__main__':
    print(json.dumps(replay(sys.argv[1]), indent=2))
