# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Verify phase-mask coverage, probabilities and matrix-element transforms."""

from fractions import Fraction
from itertools import product
from math import sqrt

from check_spectrum import dot, quadratic, sign, swap


def verify_masks(coefficients):
    m, d, r = 2, 16, 4
    a, b, g = coefficients
    labels = range(d)
    marks = [c for c in labels if not quadratic(swap(c, m), m)]
    chars = [[sign(dot(v, x)) for x in labels] for v in labels]
    seeds = [
        [r*a*(x == 0) + b + g*sign(quadratic(x, m) + dot(c, x)) for x in labels]
        for c in marks
    ]
    norm = sum(x*x for x in seeds[0])
    base = {}
    for u, v in product(labels, repeat=2):
        base[u, v] = Fraction(sum(
            sum(seed[x]*seed[x ^ u]*chars[v][x] for x in labels)**2
            for seed in seeds
        ), len(marks)*norm**2)
    for mask, u, v in product(labels, repeat=3):
        chosen = v ^ (mask if dot(mask, u) else 0)
        observed = 0
        for seed in seeds:
            real = imag = 0
            for x in labels:
                value = seed[x]*seed[x ^ u]*chars[v][x]
                shift = dot(mask, x) - dot(mask, x ^ u)
                if shift == 0:
                    real += value
                else:
                    imag += shift*value
            observed += real**2 + imag**2
        assert Fraction(observed, len(marks)*norm**2) == base[u, chosen]

    def frame(masks):
        return {
            (u, v): sum(probability*base[u, v ^ (mask if dot(mask, u) else 0)]
                        for mask, probability in masks.items())
            for u, v in product(labels, repeat=2)
        }

    generic = base[1, 2]
    axis = base[0, 1]
    fraction = generic/(1-axis+d*generic/2)
    weights = {mask: fraction for mask in labels}
    weights[0] = 1-(d-1)*fraction
    mixed = frame(weights)
    expected = (1-axis)*fraction
    assert min(mixed[u, v] for u, v in mixed if (u, v) != (0, 0)) == expected
    for dimension in range(5):
        masks = {a: Fraction(1, dimension+1)
                 for a in (0, *(1 << i for i in range(dimension)))}
        affine = frame(masks)
        rank = d*d-(d//2)*(d//(1 << dimension)-1)
        assert sum(value != 0 for value in affine.values()) == rank
    assert min(affine[u, v] for u, v in affine if (u, v) != (0, 0)) == generic/5
    return expected, weights[0]


def check_joint_examples():
    balanced = verify_masks((1, 1, 1))
    anisotropic = verify_masks((3, 4, 4))
    assert balanced == (Fraction(91, 2700), Fraction(11, 32))
    assert anisotropic == (Fraction(58056, 1693055), Fraction(571, 1456))
    assert anisotropic[0] > balanced[0]

    def root_sign(s, t):
        C = s*t*t + 4*t + s + 1
        U = 2*(s+2)*t*t + 4*t + s + 1
        return U*U*(s*t+2)*(s*t+4) - 4*(s+2)*C*C*(1-t)*((s+2)*t+s+5)

    lower, upper = Fraction(7682322933, 10**10), Fraction(7682322934, 10**10)
    assert root_sign(4, lower) < 0 < root_sign(4, upper)
    t = (lower+upper)/2
    N = t*t+t+Fraction(5, 2)
    X = t*t+t
    axis = (X*X+Fraction(1, 4)+X/5)/N**2
    bulk = (Fraction(12, 5)*t*t+Fraction(4, 5)*t+1)/(4*N**2)
    best = bulk*(1-axis)/(1-axis+8*bulk)
    assert abs(float(best)-0.0342946690) < 1e-10
    assert abs(float(1-15*bulk/(1-axis+8*bulk))-0.3883292480) < 1e-10

    # For d=4, solve 3 N^2 - 20 N + 30 = 0 to obtain L_A=1/5.
    N = (10+sqrt(10))/3
    assert abs(3*N*N-20*N+30) < 1e-12
    axis_a = 1-16/(3*N)+8/N**2
    other_axes = (1-axis_a)/2
    assert abs(axis_a-1/5) < 1e-14
    assert abs(other_axes/2-1/5) < 1e-14


if __name__ == "__main__":
    check_joint_examples()
    print("PASS exact phase-mask actions, affine ranks, and joint optimum examples")
