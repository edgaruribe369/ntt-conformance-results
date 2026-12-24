"""Exact integer reservation planner. No encryption or persistent writes here."""
from itertools import accumulate
import argparse
import json


def ints(values):
    if not isinstance(values, (list, tuple)) or any(
            type(x) is not int or x < 0 for x in values):
        raise ValueError('use an array of nonnegative integers')
    return tuple(values)


def capacity(lengths, exits):
    """Pair largest grants with smallest exit floors."""
    grants = sorted(ints(lengths), reverse=True)
    return sum(grants) - sum(max(0, b - m)
                             for b, m in zip(grants, sorted(ints(exits))))


def design(n, limits, profiles):
    caps = ints(limits)
    if (type(n) is not int or n < 1 or not caps or
            not isinstance(profiles, (list,tuple)) or not profiles):
        raise ValueError('need positive demand, at least one slot and one profile')
    profiles = [tuple(sorted(ints(f))[:len(caps)]) for f in profiles]
    if min(capacity(caps, f) for f in profiles) < n:
        return {'status': 'infeasible',
                'guarantees_at_full_caps': [capacity(caps, f) for f in profiles]}
    costs = []
    thresholds = []
    for f in profiles:
        lo, hi = 0, max(caps)
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if capacity([min(v, mid) for v in caps], f) >= n:
                hi = mid
            else:
                lo = mid
        thresholds.append(hi)
        costs.append(n + sum(max(0, hi-m) for m in f))
    cost = max(costs)
    q = thresholds[costs.index(cost)]
    grants = [min(q-1, v) for v in caps]
    extras = cost - sum(grants)
    for i, c in enumerate(caps):
        if c >= q and extras:
            grants[i] += 1
            extras -= 1
    guarantees = [capacity(grants, f) for f in profiles]
    if extras or min(guarantees) != n:
        raise ArithmeticError('check certificate')
    return {'status': 'feasible', 'reserve': cost, 'overhead': cost-n,
            'grants': grants, 'thresholds': thresholds, 'costs': costs,
            'guarantees': guarantees}


def least_writes(n, budget, profile):
    """Inverse frontier for unbounded per-slot capacity. None means infeasible."""
    if type(n) is not int or n < 1 or type(budget) is not int or budget < n:
        raise ValueError('need positive demand and a budget at least as large')
    w = 1
    for s, m in enumerate(accumulate(sorted(ints(profile))), 1):
        d = n - m
        if d <= 0:
            break
        t = (budget-d)//s
        if not t:
            return None
        w = max(w, s + (d+t-1)//t)
    return w


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('demand', type=int)
    p.add_argument('limits', type=json.loads, help='JSON array of slot limits')
    p.add_argument('profiles', type=json.loads, help='JSON array of arrays of exit floors')
    p.add_argument('--inverse-budget', type=int,
                   help='also compute the minimum number of slots for this budget without size limits')
    a = p.parse_args()
    try:
        result = design(a.demand, a.limits, a.profiles)
        if a.inverse_budget is not None:
            costs = [least_writes(a.demand, a.inverse_budget, f) for f in a.profiles]
            result['uncapped_minimum_slots'] = 'infeasible' if None in costs else max(costs)
    except ValueError as err:
        p.error(str(err))
    print(json.dumps(result, indent=2))

