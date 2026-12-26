"""Exact finite certificate and independent grid checks for a credit-planning game.

Each entry in demands is the least feasible byte total that fits a scenario,
or None if no action fits it. Pay own byte total plus penalty on missed fit.
Reported values are regrets against an oracle with the same feasible actions.
This standalone checker imports neither the primary solver nor network code.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from fractions import Fraction
from itertools import combinations
from random import Random


def matrix(base, demands, penalty):
    """Unreduced game. Rows are actions, columns are hidden demands."""
    actions = sorted(set([base] + [d for d in demands if d is not None]))
    raw = [[a + (penalty if d is None or a < d else 0)
            for d in demands] for a in actions]
    oracle = [min(c) for c in zip(*raw)]
    return actions, [[v - m for v, m in zip(row, oracle)] for row in raw]


def validate(base, demands, penalty, p, q):
    """Verify both minimax inequalities against the full finite regret matrix.

    p maps action sizes to probabilities, q maps distinct demand labels
    (including None if present) to probabilities. Missing entries are zero.
    """
    demands = list(dict.fromkeys(demands))
    assert demands and penalty > 0
    assert all(d is None or d >= base for d in demands)
    actions, loss = matrix(base, demands, penalty)
    for mix, choices in [(p, actions), (q, demands)]:
        assert set(mix) <= set(choices)
        assert min(mix.values()) >= 0 and sum(mix.values()) == 1
    upper = max(sum(p.get(a, 0) * v for a, v in zip(actions, col))
                for col in zip(*loss))
    lower = min(sum(q.get(d, 0) * v for d, v in zip(demands, row))
                for row in loss)
    assert upper == lower, (upper, lower)
    pure = min(max(row) for row in loss)
    return upper, pure


def certificate(base, demands, penalty):
    """Return (value, pure value, client mix, demand mix), all exact."""
    demands = list(dict.fromkeys(demands))
    assert demands and penalty > 0
    assert all(d is None or d >= base for d in demands)
    anchors = [d for d in demands if d is None or d == base or d >= base+penalty]
    anchor = anchors[0] if anchors else min(demands)
    start = base if anchors else anchor
    path = [start] + sorted(d for d in demands
                            if d is not None and start < d < base+penalty)
    ends = path[1:] + [start+penalty]
    lengths = [b-a for a, b in zip(path, ends)]
    probs = [Fraction(w, penalty) for w in lengths]
    p = dict(zip(path, probs))
    q = dict(zip(path[1:] + [anchor], probs))
    value, pure = validate(base, demands, penalty, p, q)
    assert value == Fraction(penalty**2-sum(w*w for w in lengths), 2*penalty)
    assert pure == penalty-max(lengths)
    assert 0 <= pure <= 2*value <= 2*pure and 2*value < penalty
    return value, pure, p, q


def simplex(total, parts):
    """All nonnegative integer allocations of total to parts cells."""
    if parts == 1:
        yield (total,)
        return
    for first in range(total+1):
        for tail in simplex(total-first, parts-1):
            yield (first,)+tail


def brute(base, demands, penalty):
    """Independently seek exact upper and lower witnesses on the 1/L grid."""
    actions, loss = matrix(base, demands, penalty)
    columns = list(zip(*loss))
    def pay(weights, costs):
        return sum(w*x for w, x in zip(weights, costs))
    high = min(max(pay(w, col) for col in columns)
               for w in simplex(penalty, len(actions)))
    low = max(min(pay(w, row) for row in loss)
              for w in simplex(penalty, len(demands)))
    assert low == high
    return Fraction(low, penalty)


def main():
    if not __debug__:
        raise SystemExit("Enable Python assertions")
    checked = grids = 0
    for k in range(1, 9):
        for ds in combinations([*range(11,18), None], k):
            for penalty in range(1,9):
                value, pure, p, q = certificate(11, ds, penalty)
                checked += 1
                if k <= 4 and penalty <= 5:
                    assert value == brute(11, ds, penalty)
                    grids += 1
    print(checked, "catalogue and price pairs,", grids, "independent grid checks")
    rng = Random(20261225)
    for _ in range(250):
        base = rng.randrange(1200,4001)
        choices = [base, None] + [base+rng.randrange(1,5000) for _ in range(28)]
        ds = rng.choices(choices, k=rng.randrange(1,40))
        price = Fraction(rng.randint(1,10000), rng.randrange(1,5))
        certificate(base, ds, price)
    print("250 seeded rational-price games passed")


if __name__ == '__main__':
    main()
