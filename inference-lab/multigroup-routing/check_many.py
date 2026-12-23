# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent conditional and distributional checks of many.py."""
from fractions import Fraction as F
from math import comb, prod
from random import Random
from itertools import product
import json
from many import plan, release, expected


def require(value, location):
    if not value:
        raise ArithmeticError(location)


INACTIVE = ((), (1,), (2,), (1, 1), (1, 2), (2, 2), (1, 1, 1), (2, 2, 2))


def target(counts, profile):
    """Independent table of integer numerators over 576."""
    ones = counts.count(1)
    twos = counts.count(2)
    if 0 in counts:
        return (576, 0, 0, 0)
    if ones+twos >= 3:
        if ones:
            return (81, 495, 0, 0) if profile == 'first' else (72, 504, 0, 0)
        return (9, 81, 486, 0) if profile == 'first' else (72, 18, 486, 0)
    if ones == 2:
        return 128, 448, 0, 0
    if twos == 2:
        return 32, 144, 400, 0
    return tuple(576*int(i == min(counts)) for i in range(4))


def condition(active, totals, other, profile):
    """Pool contributions by enumerating all decompositions of each total.
    The complement of the live count is the original reference count and
    also has the conditional law of the virtual count.
    """
    out = [F(0)]*8
    ksum = [0]*4
    total = 0
    rows = plan(active, totals, other, profile)
    for r in product(*(range(a+1) for a in active)):
        ref = tuple(t-x for t, x in zip(totals, r))
        if min(ref) < 0 or max(ref) > 3:
            require(r not in rows, 'zero row')
            continue
        m = prod(comb(a, x) for a, x in zip(active, r))*prod(comb(3, t) for t in ref)
        total += m
        for j, num in enumerate(target(ref+other, profile)):
            ksum[j] += m*num
        row = rows[r]
        require(sum(row.values()) == 1 and min(row.values()) >= 0, 'row')
        for dest, v in row.items():
            if not v:
                continue
            require(all(x >= y for x, y in zip(r, dest)), 'illegal move')
            # Averaging uniformly over the true positions gives a uniform
            # conditional output among masks with these per-group totals.
            subset_count = prod(comb(a, y) for a, y in zip(active, dest))
            for mask in range(8):
                offset = 0
                counts = []
                for a in active:
                    counts.append(((mask >> offset) & ((1 << a)-1)).bit_count())
                    offset += a
                if tuple(counts) == dest:
                    out[mask] += m*v/subset_count
    require(sum(out) == total == prod(comb(3+a, t) for a, t in zip(active, totals)),
            'conditional sum')
    for mask, value in enumerate(out):
        k = mask.bit_count()
        require(576*comb(3, k)*value == ksum[k], 'ordered target')
    return len(rows)


def direct(rates, profile):
    answer = F(0)
    for counts in product(range(4), repeat=len(rates)):
        prob = prod(comb(3, x)*p**x*(1-p)**(3-x) for x, p in zip(counts, rates))
        mean = F(sum(k*m for k, m in enumerate(target(counts, profile))), 576)
        answer += prob*mean
    require(answer == expected(rates, profile), 'mean')
    require(answer >= 3*prod(rates), 'separate')
    return answer


def main():
    rng = Random(20261222)
    n = rows = samples = zeros = 0
    means = []
    for profile in ('first', 'second'):
        for active in ((3,), (2, 1), (1, 1, 1)):
            for totals in product(*(range(1, a+4) for a in active)):
                for other in INACTIVE:
                    rows += condition(active, totals, other, profile)
                    n += 1
        for labels in product(range(3), repeat=3):
            for r in product(range(4), repeat=3):
                ref = [[1]*x+[0]*(3-x) for x in r]
                for live in product((0, 1), repeat=3):
                    y = release(labels, live, ref, rng, profile)
                    samples += 1
                    require(len(y) == 3 and all(0 <= j <= k for j, k in zip(y, live)),
                            'paired execution')
                    if any(r[g]+sum(bit for bit, tag in zip(live, labels) if tag == g) == 0
                           for g in range(3)):
                        require(sum(y) == 0, 'zero support')
                        zeros += 1
        rates = [F(1, 3), F(2, 5), F(4, 5), F(1, 2), F(5, 7), F(7, 9)]
        for size in range(1, 7):
            value = direct(rates[:size], profile)
            if size > 1:
                require(value > 3*prod(rates[:size]), 'strict gain')
            means.append(dict(groups=size, profile=profile, expected=str(value)))
        for g in (1, 2, 8, 64):
            require(expected([F(1)]*g, profile) == 3, 'all short')
            require(expected([F(0)]+[F(1)]*g, profile) == 0, 'one always long')
    return dict(conditional_plans=n, positive_rows=rows, ordered_mask_checks=8*n,
                seeded_three_group_calls=samples, forced_zero_calls=zeros, means=means)


if __name__ == '__main__':
    print(json.dumps(main(), indent=2))
