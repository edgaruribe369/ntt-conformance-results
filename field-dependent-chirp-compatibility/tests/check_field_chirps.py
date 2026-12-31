# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact binary parent checks and finite-field checks of the odd-prime gap."""

from fractions import Fraction
from itertools import product
from math import cos, factorial, pi, sin, sqrt


def dot(x, y):
    return (x & y).bit_count() % 2


def swap_halves(x, m):
    mask = (1 << m) - 1
    return ((x & mask) << m) | (x >> m)


def quadratic(x, m):
    return dot(x & ((1 << m) - 1), x >> m)


def sign(exponent):
    return (-1)**(exponent % 2)


def check_binary_walsh():
    for m in range(1, 4):
        d = 4**m
        labels = range(d)
        favorable = []
        for c in labels:
            squared_phase = sum(sign(quadratic(x, m) + dot(x, c)) for x in labels)
            assert squared_phase == (1 << m) * sign(quadratic(swap_halves(c, m), m))
            if squared_phase > 0:
                favorable.append(c)
        assert len(favorable) == (d + (1 << m)) // 2
        for c in favorable:
            z = swap_halves(c, m)
            for x in labels:
                transformed = x ^ (z if dot(c, x) else 0)
                assert quadratic(transformed, m) ^ quadratic(x, m) == dot(c, x)


def check_ququart_parent():
    labels = range(4)
    favorable = [c for c in labels if not quadratic(swap_halves(c, 1), 1)]
    effects = {}
    for c, u, v in product(favorable, labels, labels):
        raw = tuple(3 if x == 0
                    else 1 + sign(quadratic(x, 1) + dot(c, x)) for x in labels)
        assert sum(value**2 for value in raw) == 17
        moved = tuple(sign(dot(v, x ^ u))*raw[x ^ u] for x in labels)
        outcomes = (u, v, c ^ v ^ swap_halves(u, 1))
        effects[outcomes] = tuple(tuple(r*s for s in moved) for r in moved)
    assert len(effects) == 48
    for setting, outcome in product(range(3), labels):
        for x, y in product(labels, repeat=2):
            found = sum(effect[x][y] for outcomes, effect in effects.items()
                        if outcomes[setting] == outcome)
            if setting == 0:
                expected = 0 if x != y else (108 if x == outcome else 32)
            else:
                exponent = dot(outcome, x ^ y)
                if setting == 2:
                    exponent += quadratic(x, 1) + quadratic(y, 1)
                expected = 32*sign(exponent) + 19*(x == y)
            assert found == expected
    for x, y in product(labels, repeat=2):
        assert sum(effect[x][y] for effect in effects.values()) == 204*(x == y)
    alpha = Fraction(1, 2)
    amplitudes = (Fraction(7, 2), Fraction(7, 2), Fraction(3))
    # In the order F,C,A the overlap amplitudes are the values above divided
    # by sqrt(17); the clipping threshold is below every one of them.
    tau = alpha/(1+2*alpha)
    assert tau*sum(amplitudes) <= min(amplitudes)
    assert sum(x*x for x in amplitudes) - tau*sum(amplitudes)**2 == 17*(1-alpha)


def check_p5_symmetry():
    p = 5
    a = 2
    assert {pow(a, j, p) for j in range(4)} == {1, 2, 3, 4}
    for slope, label, x in product((1, 2), range(p), range(p)):
        inverse_x = pow(a, -1, p)*x % p
        acted_exponent = -(slope*inverse_x**2 + label*inverse_x)
        target_exponent = slope*x*x + a*label*x
        assert (acted_exponent-target_exponent) % p == 0
    for slope, expected in ((1, 1.0), (2, cos(pi/5))):
        values = []
        for label in range(p):
            gauss = sum(complex(cos(2*pi*(slope*x*x+label*x)/p),
                                sin(2*pi*(slope*x*x+label*x)/p))
                        for x in range(p))
            values.append(gauss.real/sqrt(p))
        assert abs(max(values)-expected) < 1e-12
        assert sum(abs(value-expected) < 1e-12 for value in values) == (1 if slope == 1 else 4)


def series_product(first, second, p):
    return [sum(first[j]*second[n-j] for j in range(n+1)) % p for n in range(8)]


def fourfold_series(p, nu, t, a, x):
    A, B = nu*x*x, t*x
    exponents = (A+B, A-B, -A+a*B, -A-a*B)
    inverse_two = pow(2, -1, p)
    values = [sum(pow(exponent, n, p) for exponent in exponents)
              * pow(factorial(n), -1, p) % p for n in range(8)]
    even = [values[n] if n % 2 == 0 else 0 for n in range(8)]
    odd = [values[n] if n % 2 else 0 for n in range(8)]
    even[0] = (values[0] + values[0] - 8)*inverse_two % p
    return even, odd


def check_cyclotomic_obstructions():
    for p in (7, 11, 19, 23, 31):
        # For primitive zeta, these two chords are nonzero and not parallel.
        assert 6 % p and 10 % p and 8 % p
        assert len({min(j % p, (-j) % p) for j in (1, 2, 3)}) == 3
    for p in (13, 17, 29, 37, 41):
        unit = next(a for a in range(p) if a*a % p == p-1)
        squares = {x*x % p for x in range(1, p)}
        by_fourth = {}
        for x in range(1, p):
            by_fourth.setdefault(pow(x, 4, p), x)
        points = tuple(list(by_fourth.values())[:3])
        for slope in set(range(1, p)) - squares:
            for t in (1, 2):
                values = [fourfold_series(p, slope, t, unit, x) for x in points]
                r0, i0 = values[0]
                r1, i1 = values[1]
                r2, i2 = values[2]
                first = series_product([a-b for a, b in zip(r1, r0)],
                                       [a-b for a, b in zip(i2, i0)], p)
                second = series_product([a-b for a, b in zip(r2, r0)],
                                        [a-b for a, b in zip(i1, i0)], p)
                determinant = [(a-b) % p for a, b in zip(first, second)]
                A2 = [(slope*x*x)**2 % p for x in points]
                vandermonde = ((A2[1]-A2[0])*(A2[2]-A2[0])*(A2[2]-A2[1])) % p
                k = t*t*pow(slope, -1, p) % p
                assert determinant[:7] == [0]*7
                assert determinant[7] == k*pow(3, -1, p)*vandermonde % p != 0


def check_p13_gap():
    p = 13
    alpha = 1/sqrt(p)
    gap = 2*alpha*(1-cos(2*pi/(3*p)))
    contrast = 2*abs(cos(2*pi/p)-cos(8*pi/p))/(p*(3+6*alpha))
    assert 3.0045e-6 < gap*contrast**2/4 < 3.0047e-6


if __name__ == "__main__":
    for check in (check_binary_walsh, check_ququart_parent, check_p5_symmetry,
                  check_cyclotomic_obstructions, check_p13_gap):
        check()
        print(f"PASS {check.__name__}")
