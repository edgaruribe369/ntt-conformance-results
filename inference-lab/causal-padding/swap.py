# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Check order comparisons and the suffix projection in The Price of Causal Padding.

Run beside padding.py with python3 -B swap.py > swap-results.json.
Calculations use rational arithmetic except for the independent direct LP.
"""
from fractions import Fraction as F
from functools import cache
from itertools import permutations
import json

from padding import check, direct_lp, solve_curve, value


@cache
def curve(order):
    return tuple(solve_curve(order))


def causal_cost(lights, heavy, eps):
    return heavy + max((1 - eps) * y - eps * x for x, y in curve(lights))


def contracted(lights, j):
    """The first j light slots precede the heavy slot."""
    if j == len(lights):
        return lights
    return lights[:j] + (sum(lights[j:]),)


def compare_curves(lower, upper):
    """Testing all merged knots covers every affine piece and the final ray."""
    a, b = curve(lower), curve(upper)
    points = {x for x, _ in a + b}
    gaps = [value(b, x) - value(a, x) for x in points]
    check(min(gaps) >= 0, ("pointwise order", lower, upper))
    return len(points)


def orders():
    grid = [F(i, 20) for i in range(1, 20)]
    results = []
    for k in (3, 4, 5):
        ascending = tuple(range(1, k + 1))
        descending = ascending[::-1]
        c = sum(ascending)
        n = swaps = knots = positions = ordered = strict = fixed = 0
        for lights in permutations(ascending):
            n += 1
            for j in range(k - 1):
                if lights[j] < lights[j + 1]:
                    other = lights[:j] + (lights[j + 1], lights[j]) + lights[j + 2:]
                    knots += compare_curves(lights, other)
                    swaps += 1
            for eps in grid:
                values = [causal_cost(contracted(lights, j), c, eps) for j in range(k+1)]
                check(values[0] == c * (1 + max(0, 1 - 2 * eps)), "heavy first")
                check(values == sorted(values), ("heavy position", lights, eps))
                check(values[-2] == values[-1], "last two positions")
                positions += k
                strict += sum(x < y for x, y in zip(values, values[1:]))
                check(causal_cost(ascending, c, eps) <= values[-1]
                      <= causal_cost(descending, c, eps), ("extrema", lights, eps))
                ordered += 1
                for j in range(1, k):
                    best = causal_cost(contracted(ascending, j), c, eps)
                    check(values[j] >= best, ("fixed position minimum", lights, j, eps))
                    fixed += 1
        results.append(dict(lights=ascending, heavy=c, permutations=n,
                            adjacent_curve_comparisons=swaps, merged_knots_checked=knots,
                            heavy_last_extremum_checks=ordered, internal_position_minimum_checks=fixed,
                            adjacent_heavy_position_checks=positions,
                            strictly_increasing_position_checks=strict))
    return dict(epsilon=list(map(str, grid)), sets=results,
                total_curve_comparisons=sum(d["adjacent_curve_comparisons"] for d in results),
                total_extremum_checks=sum(d["heavy_last_extremum_checks"] for d in results),
                total_internal_minimum_checks=sum(d["internal_position_minimum_checks"] for d in results),
                total_position_checks=sum(d["adjacent_heavy_position_checks"] for d in results))


def independent_lp():
    sets = [(1, 1), (1, 1, 1), (1, 1, 1, 1), (2, 3, 1),
            (1, 1, 5), (1, 3, 2, 4), (3, 1, 4, 1, 5)]
    grid = [F(i, 12) for i in range(13)]
    tolerance = 1e-7
    rows = []
    count = 0
    for lights in sets:
        c = sum(lights) + 1
        for j in range(len(lights)):
            order = lights[:j] + (c,) + lights[j:]
            reduced = contracted(lights, j)
            expected = []
            for eps in grid:
                predicted = causal_cost(reduced, c, eps)
                actual = direct_lp(order, eps, True)
                check(abs(actual - float(predicted)) < tolerance, ("collapse", order, eps))
                expected.append(str(predicted))
                count += 1
            rows.append(dict(original=order, reduced=reduced+(c,), expected_costs=expected))
    return dict(epsilon=list(map(str, grid)), cases=rows, total_comparisons=count,
                absolute_tolerance=tolerance, all_within_tolerance=True)


if __name__ == "__main__":
    print(json.dumps(dict(rational=orders(), unrestricted_lp=independent_lp()), indent=2))
