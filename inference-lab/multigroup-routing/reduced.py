# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact tests and fitted-law costs for two or three binary releases.

The smaller budget supplies n-a_g fresh reference bits to group g in a
block where a_g of the n live labels are g. The LP is conditional on all
augmented totals. It verifies one common ordered release law over every
possible label assignment. No solver tolerances or random samples are used.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
import json
from math import comb, prod
from pathlib import Path

import many
import pair


def check(valid, where):
    if not valid:
        raise ArithmeticError(where)


def law(n, totals):
    """Mass of K=0,...,n. Conditional on K the output subset is uniform."""
    if n not in (2, 3) or not totals or any(not 0 <= i <= n for i in totals):
        raise ValueError('invalid sample size or totals')
    k = min(totals)
    ones = totals.count(1)
    twos = totals.count(2)
    if k in (0, n):
        return tuple(F(j == k) for j in range(n+1))
    if n == 2:
        r = F(1) if ones == 1 else F(3, 4)
        return 1-r, r, F(0)
    if ones:
        if ones >= 3:
            r = F(19, 27)
        elif ones == 2:
            r = F(7, 9)
        elif twos:
            r = F(8, 9)
        else:
            r = F(1)
        return 1-r, r, F(0), F(0)
    if twos == 1:
        return F(0), F(0), F(1), F(0)
    if twos == 2:
        return F(0), F(1, 3), F(2, 3), F(0)
    return F(1, 27), F(5, 18), F(37, 54), F(0)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


@lru_cache(None)
def events(n):
    """All nonempty proper upward-closed sets of binary masks."""
    m = 1 << n
    out = []
    for flags in range(1, (1 << m)-1):
        u = {i for i in range(m) if flags & (1 << i)}
        if any(i | (1 << j) not in u for i in u for j in range(n)):
            continue
        coef = tuple(F(sum(i.bit_count() == k for i in u), comb(n, k))
                     for k in range(1, n+1))
        out.append((tuple(sorted(u)), coef))
    return out


def live_law(n, totals, labels):
    """A specified assignment of live bits leaves n-a_g slots for references."""
    masks = [sum(1 << j for j, h in enumerate(labels) if h == g)
             for g in range(len(totals))]
    mass = []
    for live in range(1 << n):
        x = F(1)
        for group_mask, i in zip(masks, totals):
            r = (live & group_mask).bit_count()
            left = n-group_mask.bit_count()
            x *= F(comb(left, i-r), comb(n, i)) if 0 <= i-r <= left else 0
        mass.append(x)
    check(sum(mass) == 1, 'live mass')
    return mass


def dual_weights(rows, target):
    """Solve the square system rows^T times weights = target, if nonsingular."""
    n = len(rows)
    matrix = [list(col)+[v] for col, v in zip(zip(*rows), target)]
    for j in range(n):
        pivot = next((k for k in range(j, n) if matrix[k][j]), None)
        if pivot is None:
            return None
        matrix[j], matrix[pivot] = matrix[pivot], matrix[j]
        matrix[j] = [x/matrix[j][j] for x in matrix[j]]
        for k in range(n):
            if k != j:
                matrix[k] = [x-matrix[k][j]*y for x, y in zip(matrix[k], matrix[j])]
    return tuple(r[-1] for r in matrix)


def certify(n, totals):
    """Check every upward event, then certify optimality by the LP dual.

    Symmetrizing over slots preserves the expected number of short releases.
    Variables are masses of K=1,...,n. For each label pattern and upward event
    U, the uniform-subset law must have mass at most the live mass on U.
    Together these inequalities suffice by monotone coupling.
    """
    q = law(n, totals)
    check(min(q) >= 0 and sum(q) == 1, 'release law')
    x = q[1:]
    objective = tuple(map(F, range(1, n+1)))
    tight = {}

    def constraint(row, rhs):
        v = dot(x, row)
        check(v <= rhs, 'primal feasibility')
        if v == rhs:
            tight[row] = rhs

    constraint((F(1),)*n, F(1))
    for i in range(n):
        constraint(tuple(-F(i == j) for j in range(n)), F(0))
    for labels in product(range(len(totals)), repeat=n):
        p = live_law(n, totals, labels)
        for event, row in events(n):
            constraint(row, sum(p[r] for r in event))
    optimum = dot(x, objective)
    baseline = n*prod(F(i, n) for i in totals)
    check(optimum >= baseline, 'product')
    check((optimum > baseline) == (min(totals) > 0 and sum(i < n for i in totals) >= 2),
          'strict improvement region')
    for rows in combinations(tight, n):
        w = dual_weights(rows, objective)
        if w is None or min(w) < 0:
            continue
        check(tuple(dot(w, col) for col in zip(*rows)) == objective, 'dual feasibility')
        check(dot(w, [tight[r] for r in rows]) == optimum, 'duality gap')
        return optimum
    raise ArithmeticError('no nonnegative dual certificate')


def tests(n):
    totals_seen, patterns, positive, records = 0, 0, 0, []
    for g in (1, 2, 3):
        for totals in combinations_with_replacement(range(n+1), g):
            value = certify(n, totals)
            totals_seen += 1
            patterns += g**n
            positive += int(all(totals))
            if g == n and all(totals):
                records.append(dict(totals=totals, mass=list(map(str, law(n, totals))),
                                    optimal_short_releases=str(value)))
    return dict(n=n, total_vectors=totals_seen, positive_total_vectors=positive,
                ordered_label_checks=patterns, upward_events=len(events(n)),
                event_inequalities=patterns*len(events(n)), exact_duals=totals_seen,
                positive_examples=records)


def predicted(n, rates):
    """Use exact convolution on the n smallest totals and fitted Bernoulli laws."""
    states = {(): F(1)}
    for p in rates:
        update = {}
        for i in range(n+1):
            w = comb(n, i)*p**i*(1-p)**(n-i)
            for state, v in states.items():
                # Only n distinct groups can appear in n slots. A larger total
                # stochastically dominates a smaller total for the same slots.
                t = tuple(sorted(state+(i,))[:n])
                update[t] = update.get(t, F(0))+w*v
        states = update
    check(sum(states.values()) == 1, 'total weights')
    opt = sum(w*dot(range(n+1), law(n, t)) for t, w in states.items())
    baseline = n*prod(rates)
    check(opt >= baseline, 'fitted product bound')
    short = {'product': baseline, 'reduced_optimum': opt}
    if n == 2:
        short['full_pair'] = pair.expected(rates)
    else:
        short['full_many_first'] = many.expected(rates, 'first')
        short['full_many_second'] = many.expected(rates, 'second')
    check(all(0 <= v <= n for v in short.values()), 'expected count')
    return {name: 10-9*v/n for name, v in short.items()}


def rounded(values):
    return {name: round(float(v), 12) for name, v in values.items()}


def costs(source):
    data = json.loads(source.read_text())
    check(len(data['groups']) == 10, 'groups')
    by_run = {}
    for run in data['runs']:
        key = run['temperature'], run['seed']
        sizes, low = run['pool_size'], run['pool_low']
        check(key not in by_run and len(low) == len(sizes) == 10 and sum(sizes) == 4500,
              'fitted data')
        rates = [F(x, y) for x, y in zip(low, sizes)]
        check(all(0 <= p <= 1 for p in rates), 'range')
        by_run[key] = rates
    seeds = (17, 41, 79)
    temps = (1, 2, 4, 8)
    check(set(by_run) == set(product(temps, seeds)), 'design')
    outputs, means = [], []
    for temp in temps:
        sums = {2: {}, 3: {}}
        for seed in seeds:
            rates = by_run[temp, seed]
            d = dict(temperature=temp, seed=seed, rates=list(map(str, rates)))
            for n in (2, 3):
                values = predicted(n, rates)
                d[str(n)] = rounded(values)
                for k, value in values.items():
                    sums[n][k] = sums[n].get(k, F(0))+value
            outputs.append(d)
        row = dict(temperature=temp)
        for n in (2, 3):
            row[str(n)] = rounded({key: v/len(seeds) for key, v in sums[n].items()})
        means.append(row)
    return dict(groups=data['groups'], mean_by_temperature=means, runs=outputs)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=Path(__file__).resolve().parent.parent /
                        'reference-reuse' / 'live-results.json')
    args = parser.parse_args()
    print(json.dumps(dict(
        scope='Exact conditional optimization at n=2,3. Each total vector is sorted. '
              'All ordered label patterns are tested for each of one, two and three groups.',
        metric='Mean conditional evaluations per request under the fitted laws. '
               'Ten families jointly, one or ten evaluations. Equal seed weights. '
               'Each full-budget rule has n fresh references per group. '
               'The reduced optimum has n observations per group including live requests. '
               'Costs exclude the root, references, controller and waiting time.',
        certificates=[tests(n) for n in (2, 3)],
        **costs(args.source)), indent=2))
