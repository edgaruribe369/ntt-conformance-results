"""Check the rational constants in the shifted pentagon proof."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as Q
from math import factorial


def alternating(function, count):
    left = sum(((-1) ** j * function(j) for j in range(count)), Q(0))
    right = left + (-1) ** count * function(count)
    return min(left, right), max(left, right)


def sin(z):
    return alternating(lambda j: z ** (2*j+1) / factorial(2*j+1), 9)


def cos(z):
    return alternating(lambda j: z ** (2*j) / factorial(2*j), 9)


def atan(z):
    return alternating(lambda j: z ** (2*j+1) / (2*j+1), 15)


def tan_upper(z):
    return sin(z)[1] / cos(z)[0]


def verify():
    lo5, hi5 = atan(Q(1, 5))
    lo239, hi239 = atan(Q(1, 239))
    pi_low, pi_high = 16*lo5 - 4*hi239, 16*hi5 - 4*lo239
    h_low, h_high = pi_low / 10, pi_high / 10
    w_lower = Q(".951")
    assert cos(h_high)[0] > w_lower
    s_lower, s_upper = Q("3.24"), Q("3.27")
    assert (s_lower / 2 - 1)**2 < (1+w_lower)/5
    assert (s_upper / 2 - 1)**2 > Q(2, 5)
    assert (Q("2.265") - 1)**2 > Q(8, 5)
    assert Q("1.11") * Q(".245") < Q(".272")
    assert s_lower / (s_lower - 6*Q(".049")) < Q("1.11")
    slack = 1 - Q(100, 103) / (1 - Q(".049") / s_lower)
    assert slack > Q(".014")
    correction = Q(".245")**2 / (Q("3.191")**2 * Q(".728"))
    assert correction < Q(".009")
    assert sin(Q(".8"))[0]**2 > Q(".5047")
    assert (sin(Q(".74"))[0]**2
            + (Q(1, 2) - Q(".8") / pi_low)**2) > Q(".5047")
    angles = tuple(map(Q, (".74", ".675", ".547", ".475", ".457", ".454")))
    for old, new in zip(angles, angles[1:]):
        assert new > h_high
        curvature = cos(2*old)[0]
        assert curvature > 0
        assert (new-h_high)**2 * curvature > Q(4, 5)*Q(".06")*Q(".245")
    upper = angles[-1]
    assert (tan_upper(upper) + tan_upper(h_high))/(2*sin(h_low)[0]) < Q("1.32")
    assert cos(2*upper)[0] > Q(".615")
    assert sin(upper)[1]**2 < Q(1, 4)
    assert Q("1.732")**2 < 3
    r = Q("2.265") / w_lower
    assert (r + 1/r + 2) / (6 * Q("1.732")) < Q(".463")
    coefficient = Q(".463") * Q("1.32")**2
    assert coefficient * Q(3, 4) < Q(".615")
    assert coefficient < 1
    print("All rational bounds for the pentagon certificate passed.")


if __name__ == "__main__":
    verify()
