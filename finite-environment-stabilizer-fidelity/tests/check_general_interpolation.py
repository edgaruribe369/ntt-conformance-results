#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check generalized Farey interpolation against available-spectrum integer partitions."""

from fractions import Fraction
from math import sqrt


def admissible(slope, sources, sinks, matrices_per_pair):
    if not slope:
        return True
    u, v = slope.numerator, slope.denominator
    return (
        sources * u * u + sinks * v * v
        - sources * sinks * matrices_per_pair * u * v
        <= max(sources, sinks)
    )


def predecessor(value, source_capacity, sink_capacity):
    return (source_capacity - value) / (
        source_capacity * sink_capacity - 1 - sink_capacity * value
    )


def bracketing_slopes(ratio, sources, sinks, matrices_per_pair):
    if admissible(ratio, sources, sinks, matrices_per_pair):
        return ratio, ratio
    capacity_in = sinks * matrices_per_pair
    capacity_out = sources * matrices_per_pair
    if capacity_in * capacity_out < 4:
        small = {
            1: [Fraction(0), Fraction(1)],
            2: [Fraction(0), Fraction(1, 2), Fraction(1)],
            3: [Fraction(0), Fraction(1, 3), Fraction(1, 2), Fraction(2, 3), Fraction(1)],
        }
        feasible = small[max(sources, sinks)]
        if sinks > sources:
            feasible = [Fraction(0)] + [1 / value for value in reversed(feasible[1:])]
        return max(x for x in feasible if x < ratio), min(x for x in feasible if x > ratio)

    reflect = ratio > Fraction(capacity_in, 2)
    lower_ratio = capacity_in - ratio if reflect else ratio
    low, high = Fraction(0), Fraction(1, capacity_out)
    while high < lower_ratio:
        low, high = high, predecessor(low, capacity_in, capacity_out)
    return (capacity_in - high, capacity_in - low) if reflect else (low, high)


def compare_with_partition_grid(sources, sinks, matrices_per_pair, dimension_limit):
    cap = sinks * matrices_per_pair
    spectral_weights = {
        (source, target): sqrt(source * target)
        for target in range(1, dimension_limit + 1)
        for source in range(min(dimension_limit, target * cap) + 1)
        if admissible(Fraction(source, target), sources, sinks, matrices_per_pair)
    }
    best = {(0, 0): 0.0}
    checked = 0
    for target in range(1, dimension_limit + 1):
        for source in range(min(dimension_limit, target * cap) + 1):
            total = max(
                best.get((source - rank, target - width), -float("inf")) + value
                for (rank, width), value in spectral_weights.items()
                if rank <= source and width <= target
            )
            best[source, target] = total
            if source == 0:
                continue
            low, high = bracketing_slopes(
                Fraction(source, target), sources, sinks, matrices_per_pair
            )
            if low == high:
                closed = sqrt(source * target)
            else:
                assert admissible(low, sources, sinks, matrices_per_pair)
                assert admissible(high, sources, sinks, matrices_per_pair)
                assert high.numerator * low.denominator - low.numerator * high.denominator == 1
                left = target * high.numerator - source * high.denominator
                right = source * low.denominator - target * low.numerator
                assert left > 0 and right > 0
                assert left * low.numerator + right * high.numerator == source
                assert left * low.denominator + right * high.denominator == target
                closed = left * sqrt(low.numerator * low.denominator)
                closed += right * sqrt(high.numerator * high.denominator)
            assert abs(closed - total) < 1e-10
            checked += 1
    return checked


if __name__ == "__main__":
    cases = sum(
        compare_with_partition_grid(m, k, p, 19)
        for m in range(1, 6)
        for k in range(1, 6)
        for p in range(1, 5)
    )
    print(f"General two-sided lattice interpolation agrees with integer DP in {cases} cases.")
