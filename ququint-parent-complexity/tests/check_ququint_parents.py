# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact nonsquare parent certificates and modeled marginal checks in dimension five."""

from collections import defaultdict
from cmath import exp
from functools import lru_cache
from itertools import permutations, product
from math import cos, pi, prod, sqrt


@lru_cache(maxsize=None)
def reduce_phase(exponent):
    """Coefficients in 1, e, e^2, e^3 for e a primitive tenth root."""
    exponent %= 10
    if exponent < 4:
        return tuple(int(k == exponent) for k in range(4))
    # e^4 = e^3 - e^2 + e - 1.
    terms = [reduce_phase(exponent - offset) for offset in (1, 2, 3, 4)]
    return tuple(a-b+c-d for a, b, c, d in zip(*terms))


class Polynomial:
    """Sparse integer polynomial in B,C,D on the tenth-root circle."""

    def __init__(self, terms):
        self.terms = {key: value for key, value in terms.items() if value}

    def __add__(self, other):
        total = defaultdict(int, self.terms)
        for key, value in other.terms.items():
            total[key] += value
        return Polynomial(total)

    def __neg__(self):
        return Polynomial({key: -value for key, value in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        total = defaultdict(int)
        for (b, c, d, e), value in self.terms.items():
            for (bb, cc, dd, ee), coefficient in other.terms.items():
                for j, remainder in enumerate(reduce_phase(e + ee)):
                    total[(b+bb, c+cc, d+dd, j)] += value * coefficient * remainder
        return Polynomial(total)

    def conjugate(self):
        total = defaultdict(int)
        for (b, c, d, exponent), value in self.terms.items():
            for j, remainder in enumerate(reduce_phase(-exponent)):
                total[(b, c, d, j)] += value * remainder
        return Polynomial(total)


def check_positive_minor():
    B = Polynomial({(1, 0, 0, 0): 1})
    C = Polynomial({(0, 1, 0, 0): 1})
    D = Polynomial({(0, 0, 1, 0): 1})
    e = Polynomial({(0, 0, 0, 1): 1})
    e_bar = e.conjugate()
    P = (B - D) + (D - C) * e
    Q = B + C + D * (e + e_bar)
    R = B + (D + D) * e + C * e * e
    P_bar, R_bar = P.conjugate(), R.conjugate()
    # Position difference one, rows x=1,2,3,4, first row divided by A.
    matrix = [
        [P, R_bar, R, Q],
        [Q * P_bar, P_bar * R, R * R_bar, R_bar * Q],
        [R * Q, R_bar * P, Q * R_bar, P_bar * R],
        [R * R_bar, Q * R, P * Q, R_bar * P],
    ]
    determinant = Polynomial({})
    for order in permutations(range(4)):
        term = matrix[0][order[0]]
        for row in range(1, 4):
            term = term * matrix[row][order[row]]
        inversions = sum(order[i] > order[j] for i in range(4) for j in range(i + 1, 4))
        determinant = determinant + (term if inversions % 2 == 0 else -term)

    # Im(e)=sin(phi); Im(e^2)=Im(e^3)=(1+T)sin(phi) with T>0.
    # Divide the resulting imaginary polynomial by -5 D sin(phi).
    coefficients = defaultdict(lambda: [0, 0])
    for (b, c, d, exponent), value in determinant.terms.items():
        if not exponent:
            continue
        assert d > 0 and value % 5 == 0
        coefficients[(b, c, d - 1)][0] -= value // 5
        if exponent > 1:
            coefficients[(b, c, d - 1)][1] -= value // 5
    expected = (
        ((4, 2, 0), (10, 10)), ((4, 1, 1), (20, 15)), ((4, 0, 2), (10, 5)),
        ((3, 3, 0), (28, 11)), ((3, 2, 1), (102, 69)), ((3, 1, 2), (137, 59)),
        ((3, 0, 3), (43, 31)), ((2, 4, 0), (13, 6)), ((2, 3, 1), (101, 77)),
        ((2, 2, 2), (276, 152)), ((2, 1, 3), (233, 181)), ((2, 0, 4), (72, 49)),
        ((1, 4, 1), (20, 20)), ((1, 3, 2), (145, 65)), ((1, 2, 3), (243, 181)),
        ((1, 1, 4), (209, 103)), ((1, 0, 5), (53, 21)), ((0, 4, 2), (12, 4)),
        ((0, 3, 3), (46, 32)), ((0, 2, 4), (74, 48)), ((0, 1, 5), (51, 22)),
        ((0, 0, 6), (2, 14)),
    )
    assert {key: tuple(value) for key, value in coefficients.items() if any(value)} == dict(expected)
    assert all(a > 0 and b > 0 for _, (a, b) in expected)


def check_equal_weight_mod31():
    modulus, phase = 31, 3
    positions = range(5)

    def power(exponent):
        return pow(phase, exponent % 30, modulus)

    root_five = sum(power(6*x*x) for x in positions) % modulus
    seed = [(root_five*(x == 0) + power(1) + power(-1+6*(2*x*x+x))) % modulus
            for x in positions]
    conjugate = [(root_five*(x == 0) + power(-1) + power(1-6*(2*x*x+x))) % modulus
                 for x in positions]
    branches = []
    for _ in range(4):
        branches.append((seed, conjugate))
        seed, conjugate = ([conjugate[3*x % 5] for x in positions],
                           [seed[3*x % 5] for x in positions])
    determinants = []
    for delta in positions:
        matrix = [[ket[x]*bra[(x-delta) % 5] for ket, bra in branches] for x in range(4)]
        value = 0
        for order in permutations(range(4)):
            inversions = sum(order[i] > order[j] for i in range(4) for j in range(i + 1, 4))
            value += (-1)**inversions * prod(matrix[i][order[i]] for i in range(4))
        determinants.append(value % modulus)
    assert determinants == [21, 18, 18, 28, 20]

    rays = set()
    for ket, _ in branches:
        for u in positions:
            for v in positions:
                ray = [ket[(x-u) % 5]*power(6*v*(x-u)) % modulus for x in positions]
                first = next(value for value in ray if value)
                rays.add(tuple(value*pow(first, -1, modulus) % modulus for value in ray))
    assert len(rays) == 100


def projector(vector):
    return [[x*y.conjugate() for y in vector] for x in vector]


def basis_vector(setting, label, slope, omega):
    positions = range(5)
    if setting == 0:
        return [complex(x == label) for x in positions]
    coefficient = slope if setting == 2 else 0
    return [omega**((coefficient*x*x+label*x) % 5)/sqrt(5) for x in positions]


def verify_marginal(matrix, vector, visibility):
    expected = projector(vector)
    for x, y in product(range(5), repeat=2):
        entry = visibility*expected[x][y] + (1-visibility)*(x == y)/5
        assert abs(matrix[x][y]-entry) < 2e-13


def check_equal_parents():
    omega = exp(2j*pi/5)
    positions = range(5)
    for slope, count, phase in ((1, 25, 0.0), (2, 100, pi/15)):
        h = 1+2*cos(phase)/sqrt(5)
        seed = [
            ((x == 0) + (exp(1j*phase)
             + exp(-1j*phase)*omega**((slope*x*x+(slope == 2)*x) % 5))/sqrt(5))
            /sqrt(3*h)
            for x in positions
        ]
        assert abs(sum(abs(z)**2 for z in seed)-1) < 1e-13
        remaining = 1 if slope == 1 else 4
        t = 0 if slope == 1 else 1
        effects = {}
        for _ in range(remaining):
            for u, v in product(positions, repeat=2):
                labels = (u, v, (t+v-2*slope*u) % 5)
                shifted = [omega**((v*(x-u)) % 5)*seed[(x-u) % 5] for x in positions]
                effects[labels] = projector(shifted)
            seed = [seed[3*x % 5].conjugate() for x in positions]
            t = 2*t % 5
        assert len(effects) == count
        visibility = (5*h/3-1)/4
        for setting, label in product(range(3), positions):
            selected = [effect for outcomes, effect in effects.items()
                        if outcomes[setting] == label]
            matrix = [[sum(effect[x][y] for effect in selected)/(5*remaining)
                       for y in positions] for x in positions]
            verify_marginal(matrix, basis_vector(setting, label, slope, omega), visibility)


def check_pair_endpoint():
    omega = exp(2j*pi/5)
    positions = range(5)
    norm = sqrt(2+2/sqrt(5))
    seed = [(1-omega**((2*x*x) % 5))/(sqrt(5)*norm) for x in positions]
    effects = {}
    for u, v in product(positions, repeat=2):
        shifted = [omega**((v*(x-u)) % 5)*seed[(x-u) % 5] for x in positions]
        effects[u, v] = projector(shifted)
    eta_pair = (3+sqrt(5))/8
    for setting, label in product(range(3), positions):
        weights = {}
        for u, v in effects:
            if setting == 0:
                weights[u, v] = (u != label)/4
            elif setting == 1:
                weights[u, v] = int(v == label)
            else:
                weights[u, v] = int((v-4*u) % 5 == label)
        matrix = [[sum(weights[k]*effect[x][y] for k, effect in effects.items())/5
                   for y in positions] for x in positions]
        visibility = 1/16 if setting == 0 else eta_pair
        verify_marginal(matrix, basis_vector(setting, label, 2, omega), visibility)


if __name__ == "__main__":
    check_positive_minor()
    check_equal_weight_mod31()
    check_equal_parents()
    check_pair_endpoint()
    print("PASS exact determinant positivity and 100 distinct equal-weight rays")
    print("PASS both equal-weight parents and the 25-outcome pair limit")
