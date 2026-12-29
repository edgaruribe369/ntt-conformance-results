# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Rational interval check for the weighted dense-stability moment."""

from fractions import Fraction as F
from math import isqrt
from unittest import TestCase


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def multiply(x, y):
    corners = [a * b for a in x for b in y]
    return min(corners), max(corners)


def scale(c, x):
    return multiply((F(c), F(c)), x)


def reciprocal(x):
    if x[0] <= 0:
        raise ValueError("The denominator must be strictly positive")
    return 1 / x[1], 1 / x[0]


def square_root(x):
    scale = 10**12
    roots = [isqrt(v.numerator * scale**2 // v.denominator) for v in x]
    return F(roots[0], scale), F(roots[1] + 1, scale)


def u_at(x):
    return ((1 - x * x) / (1 + x * x)) ** 2


def angle_integrals(parts=1024):
    gamma = F(3, 4), F(19, 25)
    slots = [(F(0), F(0))] * 4
    one = F(1), F(1)
    for index in range(parts):
        tlo, thi = F(index, parts), F(index + 1, parts)
        u = u_at(thi), u_at(tlo)
        one_minus_u = 1 - u[1], 1 - u[0]
        a = add(one, multiply(gamma, u))
        b = add(one, scale(F(1, 2), multiply(gamma, one_minus_u)))
        ab = multiply(a, b)
        c = add(multiply(add((4, 4), scale(2, u)), b),
                multiply(add((4, 4), scale(-1, u)), a))
        d = multiply(c, reciprocal(multiply(ab, square_root(multiply(add(one, u), ab)))))
        d = multiply(d, (2 / (1 + thi**2), 2 / (1 + tlo**2)))
        p = add(u, (F(-1, 3), F(-1, 3)))
        q = add(scale(F(3, 2), multiply(u, one_minus_u)), scale(-1, multiply(p, p)))
        r = add(scale(F(3, 4), add(one, u)), scale(-5, multiply(u, one_minus_u)))
        slots = [add(old, scale(F(1, parts), multiply(d, new)))
                 for old, new in zip(slots, [one, p, q, r])]
    return slots


class DenseMomentTests(TestCase):
    def test_weighted_nonnegative_moment(self):
        constant, mixed, axial, first_harmonic = angle_integrals()
        self.assertGreater(constant[0], 6)
        self.assertGreater(mixed[0], F(1, 2))
        self.assertLess(mixed[1], 1)
        self.assertGreater(axial[0], F(1, 5))
        self.assertGreater(first_harmonic[0], 3)
        self.assertGreater(axial[0] - max(x * x for x in mixed) / (8 * constant[0]), 0)


def subtract(x, y):
    return add(x, scale(-1, y))


def square(x):
    if x[0] <= 0 <= x[1]:
        return F(0), max(x[0] ** 2, x[1] ** 2)
    return min(x[0] ** 2, x[1] ** 2), max(x[0] ** 2, x[1] ** 2)


def weighted_constraint_integrals(parts=768):
    gamma = F(3, 4), F(19, 25)
    zero = (F(0), F(0))
    one = (F(1), F(1))
    cap_sq = (F(196, 15625), F(196, 15625))
    slots = [zero] * 7
    for index in range(parts):
        tlo, thi = F(index, parts), F(index + 1, parts)
        u = u_at(thi), u_at(tlo)
        omu = subtract(one, u)
        a = add(one, multiply(gamma, u))
        b = add(one, scale(F(1, 2), multiply(gamma, omu)))
        inv_a = reciprocal(a)
        inv_b = reciprocal(b)
        inv_ab = multiply(inv_a, inv_b)
        c = add(multiply(add((4, 4), scale(2, u)), b),
                multiply(add((4, 4), scale(-1, u)), a))
        k_num = add(multiply(subtract(scale(5, gamma), (3, 3)), u), scale(-2, gamma))
        k_sq = square(multiply(k_num, reciprocal(c)))
        weight = multiply(c, square_root(multiply(inv_ab, reciprocal(add(one, u)))))
        weight = multiply(weight, (2 / (1 + thi**2), 2 / (1 + tlo**2)))

        def spin_two(aa, bb, ab, tt, ee):
            xx = scale(F(2, 15), multiply(aa, square(inv_a)))
            yy = multiply(add(scale(F(1, 120), bb), scale(F(1, 20), tt)), square(inv_b))
            xy = scale(F(-1, 30), multiply(ab, inv_ab))
            zz = scale(F(1, 20), multiply(ee, inv_ab))
            diag = add(xx, yy)
            average = scale(F(1, 4), add(diag, scale(2, xy)))
            anisotropy = add(scale(F(1, 4), add(diag, scale(-2, xy))), zz)
            return subtract(multiply(cap_sq, anisotropy), multiply(k_sq, average))

        alpha = (omu, u)
        beta = (add(one, u), omu)
        v = multiply(u, omu)
        z = scale(F(1, 2), square(omu))
        tests = [
            spin_two(multiply(alpha[i], alpha[j]), multiply(beta[i], beta[j]),
                     scale(F(1, 2), add(multiply(alpha[i], beta[j]), multiply(alpha[j], beta[i]))),
                     scale(1 if i == j else -1, z), scale(1 if i == j else -1, v))
            for i, j in ((0, 0), (0, 1), (1, 1))
        ]
        for aa, norm in ((scale(2, v), scale(F(1, 2), add(one, u))), (z, omu)):
            ee = subtract(norm, aa)
            tt = subtract(subtract((2, 2), scale(F(3, 2), aa)), scale(2, ee))
            tests.append(spin_two(aa, aa, scale(-1, aa), tt, ee))
        for aa in (u, scale(F(1, 2), omu)):
            ss = scale(F(1, 24), multiply(aa, square(inv_b)))
            qq = add(ss, scale(F(1, 12), multiply(subtract(one, aa), inv_ab)))
            tests.append(subtract(multiply(cap_sq, qq), multiply(k_sq, ss)))
        # Round outwards before accumulation to keep exact denominators small.
        precision = 10**15
        for i, val in enumerate(tests):
            dx = scale(F(1, parts), multiply(weight, val))
            low, high = (coordinate * precision for coordinate in dx)
            enclosure = (F(low.numerator // low.denominator, precision),
                         F(high.numerator // high.denominator + 1, precision))
            slots[i] = add(slots[i], enclosure)
    return slots


class WeightedCauchyTests(TestCase):
    def test_refined_bound_with_deterministic_rational_intervals(self):
        h00, h01, h11, *other = weighted_constraint_integrals()
        self.assertGreater(h00[0], 0)
        self.assertGreater(h11[0], 0)
        self.assertGreater(h00[0] * h11[0] - max(x * x for x in h01), 0)
        self.assertTrue(all(interval[0] > 0 for interval in other))
        outer = ((1812, 1981), (1189, 1285), (941, 1041), (976, 1223),
                 (468, 723), (4917, 5175), (4751, 4920))
        for (low, high), (outer_low, outer_high) in zip((h00, h01, h11, *other), outer):
            self.assertGreaterEqual(10**6 * low, outer_low)
            self.assertLessEqual(10**6 * high, outer_high)
