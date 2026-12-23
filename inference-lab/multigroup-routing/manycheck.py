# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact upward-set and mean comparisons for two three-slot controllers.

A short path is a success. The four entries of each target law give the
probabilities of 0, 1, 2 and 3 short releases, before the uniform choice of
positions. Inactive groups can be compressed to eight positive summaries.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, prod
import json


PROFILES = {'first': (55, 9, 54), 'second': (56, 2, 54)}
INACTIVE = ((), (1,), (2,), (1, 1), (1, 2), (2, 2),
            (1, 1, 1), (2, 2, 2))
PATTERNS = ((3,), (2, 1), (1, 1, 1))


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


@lru_cache(None)
def mass(n, successes, draws, observed):
    if observed > successes or draws-observed > n-successes:
        return F(0)
    return F(comb(successes, observed)*comb(n-successes, draws-observed),
             comb(n, draws))


@lru_cache(None)
def target(profile, weak):
    if 0 in weak:
        return (1, 0, 0, 0)
    if len(weak) >= 3:
        x, y, z = PROFILES[profile]
        if 1 in weak:
            return (F(64-x, 64), F(x, 64), 0, 0)
        return (F(64-y-z, 64), F(y, 64), F(z, 64), 0)
    if weak == (1, 1):
        return (F(2, 9), F(7, 9), 0, 0)
    if weak == (2, 2):
        return (F(2, 36), F(9, 36), F(25, 36), 0)
    return tuple(int(k == min(weak, default=3)) for k in range(4))


def upper_sets(grid):
    # Return all nonempty proper upward-closed subsets as tuples of indices.
    for mask in range(1, 2**len(grid)-1):
        ids = tuple(j for j in range(len(grid)) if mask >> j & 1)
        if all(h in ids for j in ids for h in range(len(grid))
               if all(x <= y for x, y in zip(grid[j], grid[h]))):
            yield ids


def verify():
    rows = []
    for profile in PROFILES:
        for weak in INACTIVE:
            law = target(profile, weak)
            require(min(law) >= 0 and sum(law) == 1, 'probability')
            gain = sum(k*p for k, p in enumerate(law)) - 3*prod(F(i, 3) for i in weak)
            require(gain > 0 if len(weak) >= 2 else gain == 0, 'mean comparison')
        for alpha in PATTERNS:
            grid = list(product(*(range(a+1) for a in alpha)))
            up = list(upper_sets(grid))
            split = [F(prod(comb(a, count) for a, count in zip(alpha, r)),
                       comb(3, sum(r))) for r in grid]
            cases = tests = tight = 0
            smallest = F(1)
            # Any zero total, active or inactive, forces zero output.
            for totals in product(*(range(1, 4+a) for a in alpha)):
                actual = [prod(mass(3+a, n, a, u) for a, n, u in zip(alpha, totals, r))
                          for r in grid]
                abstract = {}
                for counts in product(range(4), repeat=len(alpha)):
                    w = prod(mass(3+a, n, 3, i) for a, n, i in zip(alpha, totals, counts))
                    if w:
                        abstract[tuple(counts)] = w
                require(sum(actual) == sum(abstract.values()) == 1, 'normalization')
                for inactive in INACTIVE:
                    cases += 1
                    mixture = [F(0)]*4
                    for counts, w in abstract.items():
                        weak = tuple(sorted(i for i in counts+inactive if i != 3))
                        for k, prob in enumerate(target(profile, weak)):
                            mixture[k] += w*prob
                    demand = [mixture[sum(r)]*s for r, s in zip(grid, split)]
                    require(sum(demand) == 1 and min(demand) >= 0, 'output')
                    slack = [x-y for x, y in zip(actual, demand)]
                    for U in up:
                        gap = sum(slack[j] for j in U)
                        require(gap >= 0, (profile, alpha, totals, inactive, U, gap))
                        tests += 1
                        if not gap:
                            tight += 1
                        else:
                            smallest = min(smallest, gap)
            rows.append(dict(profile=profile, active=alpha, cases=cases,
                             upper_sets=len(up), inequalities=tests, tight=tight,
                             minimum_positive=str(smallest)))
    return dict(profiles_in_sixty_fourths=PROFILES,
                inactive_summaries=INACTIVE, results=rows,
                cases=sum(r['cases'] for r in rows),
                inequalities=sum(r['inequalities'] for r in rows),
                tight=sum(r['tight'] for r in rows))


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2))
