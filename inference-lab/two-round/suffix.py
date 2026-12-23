# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Two-round minimax excess queries, using exact rational suffix moments.

solve(h) returns (cost, distribution). Distribution is a list of pairs
(probability, first-round ranks). Ranks are one-based, largest bound first.
Use draw(distribution, rng) to sample without converting to floating point.
Run python3 -B suffix.py for a JSON report. Only the standard library is used.
"""

from fractions import Fraction as F
import json
import math
import random


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def inverse(a):
    """Value and right derivative of the concave piecewise-affine inverse.
    Extend to negative arguments with the line 1 + a.
    """
    k = 1 if a < 0 else (1 + math.isqrt(1 + (8*a).numerator // (8*a).denominator)) // 2
    return F(k+1, 2) + a / k, F(1, k)


def slack(h, t):
    """Final feasibility slack and right derivative. Requires h>=2."""
    if h < 2:
        raise ValueError("slack requires at least two ranks")
    t = F(t)
    a = da = F(0)
    for i in range(1, h-1):
        mu, slope = inverse(a)
        a += mu - max(0, i-t)
        da += slope * da + int(t < i)
    mu, slope = inverse(a)
    return t + mu - (h-1), 1 + slope * da


def value(h):
    """Exact optimum V_h by finitely many increasing tangent steps."""
    if h < 1:
        raise ValueError("the rank count must be positive")
    if h <= 2:
        return F(0)
    t = F(0)
    for _ in range(h*h + 2):
        f, d = slack(h, t)
        if f == 0:
            return t
        check(f < 0 and d >= 1, "invalid tangent")
        t -= f/d
    raise ArithmeticError("tangent iteration bound exceeded")


def make_law(h, t):
    """Sparse exact first-round distribution at a feasible target t."""
    t = F(t)
    law = [(F(1), ())]
    for i in range(h):
        j = h-i
        need = max(F(0), i-t)
        nxt = []
        # Each tuple s consists of ranks >j already selected.
        # Small |s| means large z, hence consumes the quota efficiently.
        for p, s in sorted(law, key=lambda row: (len(row[1]), row[1])):
            z = i-len(s)
            take = min(p, need/z) if z else F(0)
            if take:
                nxt.append((take, (j,)+s))
                need -= z*take
            if p > take:
                nxt.append((p-take, s))
        check(need == 0, "target is infeasible")
        check(len(nxt) <= len(law)+1, "non-sparse transition")
        sizes = {len(s) for _, s in nxt}
        check(max(sizes)-min(sizes) <= 1, "nonadjacent suffix states")
        law = nxt
    return law


def expected_excess(h, law):
    """Compute directly from second-round behavior on each hard instance."""
    check(sum(p for p, _ in law) == 1, "not a distribution")
    result = []
    for j in range(1, h+1):
        # Hit j: [1,j] plus first-round ranks above j. Miss j: all h.
        result.append(sum(p*(sum(i > j for i in s) if j in s else h-j)
                          for p, s in law))
    return result


def solve(h):
    t = value(h)
    law = make_law(h, t)
    actual = expected_excess(h, law)
    check(actual == [min(F(h-j), t) for j in range(1, h+1)], "row losses")
    check(max(actual) == t, "worst loss")
    return t, law


def draw(law, rng):
    """Exact sampling. rng must supply randrange(stop)."""
    denominator = math.lcm(*(p.denominator for p, _ in law))
    pos = rng.randrange(denominator)
    for p, s in law:
        pos -= p.numerator * (denominator // p.denominator)
        if pos < 0:
            return s
    raise ValueError("probability mass below one")


def estimate(h, steps=52):
    """Large-h arithmetic check only. Returns a floating-point estimate."""
    if h < 1:
        raise ValueError("the rank count must be positive")
    if h <= 2:
        return 0.
    lo, hi = 0., float(h-1)
    for _ in range(steps):
        t = (lo+hi)/2
        a = 0.
        for i in range(1, h):
            k = int((1+math.sqrt(1+8*a))/2)
            mu = (k+1)/2 + a/k
            if i-t > mu:
                lo = t
                break
            a += mu - max(0., i-t)
        else:
            hi = t
    return (lo+hi)/2


def report():
    table = []
    for h in range(1, 17):
        t, law = solve(h)
        check(abs(estimate(h)-float(t)) < 1e-9, "floating check")
        if h >= 2:
            delta = F(1, 10**10)
            check(slack(h, t-delta)[0] < 0 < slack(h, t+delta)[0], "root check")
        table.append({"h": h, "value": str(t), "value_decimal": round(float(t), 10),
                      "first_round_law": [[str(p), list(s)] for p, s in law],
                      "loss_by_rank": [str(v) for v in expected_excess(h, law)]})
    rng = random.Random(20261222)
    _, law = solve(10)
    choices = {s for p,s in law if p > 0}
    check(all(draw(law, rng) in choices for _ in range(200)), "sampling check")
    return {"scope": "Two rounds, no limit on batch width, strictly ordered plausible ranks",
            "indexing": "Ranks 1..h in decreasing bound order",
            "exact": table,
            "asymptotic_ratio": round(1/(1+math.exp(math.pi/(3*math.sqrt(3)))), 12),
            "estimates_per_h_minus_one": {str(h): round(estimate(h)/(h-1), 10)
                                            for h in (32, 128, 512, 2048, 8192)}}


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
