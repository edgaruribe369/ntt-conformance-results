"""Check the finite-copy drift and optimal capped block allocations."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from math import prod

from check_critical_fraction import exact_fixed_fraction, partitions


def vandermonde(points):
    return prod(left - right for i, left in enumerate(points) for right in points[i + 1:])


def increments(points):
    dimension = len(points)
    original = vandermonde(points)
    choices = []
    for index in range(dimension):
        shifted = list(points)
        shifted[index] += 1
        weight = Fraction(vandermonde(shifted), dimension * original)
        assert weight >= 0
        if weight:
            choices.append((shifted, weight, index))
    assert sum(weight for _, weight, _ in choices) == 1
    return choices


def drift(points):
    dimension = len(points)
    return sum((dimension - 1 - 2 * index) * weight
               for _, weight, index in increments(points))


def check_drifts():
    checked = 0
    for dimension in range(2, 8):
        first = list(range(dimension - 1, -1, -1))
        assert sum(weight * drift(points) for points, weight, _ in increments(first)) < drift(first)
        for copies in range(13):
            for shape in partitions(copies, dimension, copies):
                points = [width + dimension - 1 - index for index, width in enumerate(shape)]
                actual = sum(weight * drift(next_points)
                             for next_points, weight, _ in increments(points))
                assert actual <= drift(points)
                checked += 1
    return checked


def check_allocations():
    checked = 0
    for dimension in range(2, 6):
        information = [Fraction(0)]
        for copies in range(1, 21):
            fraction = exact_fixed_fraction(dimension, copies)
            information.append(copies * (dimension**2 - 1) * fraction)
        increments_trace = [b - a for a, b in zip(information, information[1:])]
        assert all(b >= a for a, b in zip(increments_trace, increments_trace[1:]))
        for bound in range(1, 10):
            best = [Fraction(0)]
            for total in range(1, 21):
                best.append(max(information[k] + best[total - k]
                                for k in range(1, min(total, bound) + 1)))
                quotient, remainder = divmod(total, bound)
                assert best[-1] == quotient * information[bound] + information[remainder]
                checked += 1
    return checked


if __name__ == "__main__":
    print(f"{check_drifts()} exact Young diagram drift inequalities checked.")
    print(f"{check_allocations()} capped block allocations matched dynamic programming.")
