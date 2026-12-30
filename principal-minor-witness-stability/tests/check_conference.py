"""Exact rational checks of the three-profile ququart conference support."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from itertools import combinations
from math import prod
from unittest import TestCase, main


def candidates(k):
    return [
        (1,) * (4-j) + tuple((k+j-1+a)//j for a in range(j)) for j in range(1, 5)
    ]


def characteristic(occupation, shift):
    degree = len(occupation)
    minors = (1, shift, shift**2-1, shift*(shift**2-3), (shift**2-3)**2)
    return [
        (-1)**j * minors[j] * sum(map(prod, combinations(occupation, j)))
        for j in range(degree+1)
    ]


def evaluate(coefficients, t):
    value = 0
    for coefficient in coefficients:
        value = value*t + coefficient
    return value


def top_bracket(occupation, shift):
    # Sylvester's criterion characterizes t strictly above the largest root.
    leading = [characteristic(occupation[:i], shift) for i in range(1, 5)]
    low = Fraction(0)
    high = Fraction(sum(occupation))*(abs(shift)+2)
    if all(evaluate(p, low) > 0 for p in leading):
        return low, low
    for _ in range(28):
        middle = (low+high)/2
        if all(evaluate(p, middle) > 0 for p in leading):
            high = middle
        else:
            low = middle
    return low, high


class QuquartConference(TestCase):
    def test_full_balance_strictly_loses(self):
        for k in range(5, 31):
            *other, balanced = candidates(k)
            for shift in map(Fraction, ('-17/10', '-1', '0', '1/2', '1', '17/10')):
                _, balanced_upper = top_bracket(balanced, shift)
                other_lower = max(top_bracket(profile, shift)[0] for profile in other)
                self.assertGreater(other_lower, balanced_upper, (k, shift))

    def test_all_three_profiles_can_be_required(self):
        for index, shift in ((0, 1), (1, 0), (2, -1)):
            bounds = [top_bracket(profile, shift) for profile in candidates(5)]
            self.assertGreater(bounds[index][0], max(
                bounds[other][1] for other in range(len(bounds)) if other != index
            ))


if __name__ == "__main__":
    main()
