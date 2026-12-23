# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Check the change in rank-assignment loss near H=2R.

Run python3 -B transition.py > transition-results.json. The construction
uses integer weights. Independent numerical LP checks import rounds.py.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import lcm
import json
from rounds import check, flow, exhaustive, losses, TOL


def component_sizes(h, r):
    d = h-2*r
    if not 0 <= d <= r-2:
        raise ValueError('requires 2R <= H <= 3R-2')
    a, b = divmod(r+d, d+1)
    return [a+1]*b + [a]*(d+1-b)


def mixture(h, r):
    """Yield integer mass and the lengths of the consecutive round blocks."""
    sizes = component_sizes(h, r)
    a = min(sizes)
    period = lcm(*(n-1 for n in sizes))

    def join(side, phase):
        out = []
        for n in sizes:
            # One shared phase suffices, as only the uniform marginal of
            # the triple position in each component is used in the bound.
            k = phase % (n-1)
            middle = [2]*k+[3]+[2]*(n-2-k)
            if side == 0:
                part = [2]*n
            elif side == 1:
                part = [1]+middle
            else:
                part = middle+[1]
            if out:
                # Identify the last rank and round with the next first.
                out[-1] += part[0]-1
                out.extend(part[1:])
            else:
                out.extend(part)
        return out

    yield period, join(0, 0)
    for side in (1, 2):
        for phase in range(period):
            yield a-1, join(side, phase)


def weighted_minimum(h, r):
    """Integer DP over every suffix state, without sorting or LP pruning."""
    @lru_cache(None)
    def dp(c):
        j = h-sum(c)
        if j == 0:
            return 0
        w = 1+int(j in (1, h-1))
        return min(w*sum(c[:b+1])+dp(c[:b]+(c[b]+1,)+c[b+1:])
                   for b in range(r))
    answer = dp((0,)*r)
    dp.cache_clear()
    return answer


def verify(h, r):
    d = h-2*r
    a = min(component_sizes(h, r))
    lower, upper = F(r+2*d+2, h+1), F(a+1, 2*a-1)
    check(lower == F(1, 2)+F(3*(d+1), 2*(h+1)), 'lower expression')
    check(lower <= upper, 'ordered bounds')
    mass = 0
    totals = [0]*h
    count = 0
    for weight, widths in mixture(h, r):
        check(len(widths) == r and min(widths) >= 1 and sum(widths) == h,
              'assignment shape')
        # A sorted assignment pays the remaining width of its own block.
        costs = [v for n in widths for v in range(n-1, -1, -1)]
        if h <= 12:
            ranks = [k for k, width in enumerate(widths) for _ in range(width)]
            check(costs == losses(ranks), 'direct row costs')
        totals = [x+weight*y for x, y in zip(totals, costs)]
        mass += weight
        count += 1
    check(F(max(totals), mass) == upper, 'upper mixture')
    result = dict(H=h, R=r, d=d, lower=str(lower), upper=str(upper))
    if h <= 12:
        check(weighted_minimum(h, r) == r+2*d+2, 'endpoint dual')
        value = flow(h, r)[0]
        check(float(lower)-TOL <= value <= float(upper)+TOL, 'flow bounds')
        result['state_lp'] = round(value, 10)
        if r**h <= 65536:
            exact_matrix = exhaustive(h, r)
            check(abs(exact_matrix-value) <= TOL, 'full assignment LP')
            result['assignment_lp'] = round(exact_matrix, 10)
    return count, result


def report():
    rows = []
    counts = dict(mixtures=0, weighted_terms=0, state_lp=0,
                  integer_endpoint_dp=0, assignment_lp=0)
    for h in range(4, 65):
        for r in range(2, h//2+1):
            if h > 3*r-2:
                continue
            terms, row = verify(h, r)
            counts['mixtures'] += 1
            counts['weighted_terms'] += terms
            if 'state_lp' in row:
                counts['integer_endpoint_dp'] += 1
                counts['state_lp'] += 1
                counts['assignment_lp'] += int('assignment_lp' in row)
                rows.append(row)
    return dict(scope='2R <= H <= 3R-2, H <= 64. Integer-weight mixtures. '
                      'Unrestricted endpoint DP and state LP through H=12. '
                      'Direct LP when R**H <= 65536.',
                lp_tolerance=TOL, passed=counts, comparisons=rows)


if __name__ == '__main__':
    print(json.dumps(report(), indent=2))
