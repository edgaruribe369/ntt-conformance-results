# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check the orbit cubics and explicit parent over Q(omega)."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, permutations, product
from math import prod, sqrt


@dataclass(frozen=True)
class Cyclotomic:
    """a + b*omega, with omega**2 + omega + 1 = 0."""

    a: Fraction
    b: Fraction = Fraction(0)

    def __add__(self, other):
        other = scalar(other)
        return Cyclotomic(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Cyclotomic(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-scalar(other))

    def __mul__(self, other):
        other = scalar(other)
        return Cyclotomic(self.a*other.a - self.b*other.b,
                          self.a*other.b + self.b*other.a - self.b*other.b)

    __rmul__ = __mul__

    def conjugate(self):
        return Cyclotomic(self.a - self.b, -self.b)

    def rational(self):
        assert not self.b
        return self.a


def scalar(value):
    return value if isinstance(value, Cyclotomic) else Cyclotomic(Fraction(value))


PHASES = (scalar(1), Cyclotomic(Fraction(0), Fraction(1)),
          Cyclotomic(Fraction(-1), Fraction(-1)))
AXES = range(3)
I = tuple(tuple(scalar(int(i == j)) for j in AXES) for i in AXES)
ZERO = tuple(tuple(scalar(0) for _ in AXES) for _ in AXES)
TRIPLES = tuple(combinations(range(4), 3))


def phase(exponent):
    return PHASES[exponent % 3]


def scaler(factor, matrix):
    return tuple(tuple(factor * entry for entry in row) for row in matrix)


def matrix_sum(matrices):
    matrices = tuple(matrices)
    return tuple(tuple(sum(matrix[i][j] for matrix in matrices) for j in AXES)
                 for i in AXES)


def outer(vector, inverse_norm=Fraction(1)):
    vector = tuple(map(scalar, vector))
    return tuple(tuple(inverse_norm * first * second.conjugate() for second in vector)
                 for first in vector)


def projector(setting, label):
    if setting == 0:
        return outer(tuple(int(i == label) for i in AXES))
    slope = (0, 0, 1, -1)[setting]
    vector = tuple(phase(slope*x*x + label*x) for x in AXES)
    return outer(vector, Fraction(1, 3))


def trace(matrix):
    return sum(matrix[i][i] for i in AXES).rational()


def determinant(matrix):
    total = scalar(0)
    for indices in permutations(AXES):
        inversions = sum(indices[i] > indices[j] for i, j in combinations(AXES, 2))
        total += (-1)**inversions * prod(matrix[i][indices[i]] for i in AXES)
    return total.rational()


def spectral_coefficients(matrix):
    second = sum((matrix[i][i]*matrix[j][j]-matrix[i][j]*matrix[j][i]).rational()
                 for i, j in combinations(AXES, 2))
    return trace(matrix), second, determinant(matrix)


def weighted_matrix(labels, weights):
    return matrix_sum(scaler(w, projector(i, label))
                      for i, (label, w) in enumerate(zip(labels, weights)))


def shift(u, v):
    return u, v, v-2*u, v+2*u


def orbit_coordinates(labels):
    a, b, plus, minus = labels
    return (plus-b+2*a) % 3, (minus-b-2*a) % 3


def concurrent(t, s):
    return (t == 0, s == 0, t == s, (t+s) % 3 == 0)


def check_all_orbit_cubics():
    weights_to_check = ((1, 1, 1, 1), (3, 2, 2, 2), (0, 1, 1, 1),
                        (0, 0, 2, 1), (2, 5, 1, 4), (-1, -1, -1, -1),
                        (-2, 3, -4, 5), (-2, -1, 0, 3))
    for weights in weights_to_check:
        observed = []
        p2 = sum(weights[i]*weights[j] for i, j in combinations(range(4), 2))
        for labels in product(AXES, repeat=4):
            zero = concurrent(*orbit_coordinates(labels))
            matrix = weighted_matrix(labels, weights)
            expected_determinant = Fraction(sum(
                prod(weights[i] for i in triple)
                for triple, vanishes in zip(TRIPLES, zero) if not vanishes), 3)
            assert spectral_coefficients(matrix) == (
                sum(weights), Fraction(2*p2, 3), expected_determinant
            )
            observed.append(expected_determinant)
        omitted_products = [prod(weights[i] for i in triple) for triple in TRIPLES]
        assert max(observed) == Fraction(max(0, sum(omitted_products) - min(omitted_products)), 3)
    assert all(sum(concurrent(t, s)) == (4 if (t, s) == (0, 0) else 1)
               for t, s in product(AXES, repeat=2))


def displace(vector, u, v):
    return tuple(phase(v*((x-u) % 3)) * vector[(x-u) % 3] for x in AXES)


def find_parent(labels, seed, norm_squared):
    """The parity mixture, expressed directly as 18 labeled positive effects."""
    effects = {}
    for sign in (1, -1):
        reflected_seed = tuple(seed[(sign*x) % 3] for x in AXES)
        for u, v in product(AXES, repeat=2):
            outcomes = tuple((sign*label + step) % 3
                             for label, step in zip(labels, shift(u, v)))
            effect = outer(displace(reflected_seed, u, v), Fraction(1, 6*norm_squared))
            effects[outcomes] = matrix_sum((effects.get(outcomes, ZERO), effect))
    return effects


def check_marginals(effects, visibilities):
    assert matrix_sum(effects.values()) == I
    for setting, visibility in enumerate(visibilities):
        for label in AXES:
            found = matrix_sum(effect for outcomes, effect in effects.items()
                               if outcomes[setting] == label)
            expected = matrix_sum((scaler(visibility, projector(setting, label)),
                                   scaler((1-visibility)/3, I)))
            assert found == expected


def check_rational_parent():
    labels, weights, seed = (0, 0, 1, 2), (3, 2, 2, 2), (2, 0, 1)
    effects = find_parent(labels, seed, 5)
    assert len(effects) == len(set(effects.values())) == 18
    assert all(trace(effect) == Fraction(1, 6) for effect in effects.values())
    check_marginals(effects, (Fraction(7, 10), *([Fraction(2, 5)]*3)))
    matrix = weighted_matrix(labels, weights)
    assert matrix == tuple(tuple(scalar(value) for value in row)
                           for row in ((5, 0, 2), (0, 2, 0), (2, 0, 2)))
    assert spectral_coefficients(matrix) == (9, 20, 12)  # eigenvalues 6, 2, 1
    assert tuple(sum(entry * value for entry, value in zip(row, seed)).rational()
                 for row in matrix) == tuple(6 * value for value in seed)
    altered = (Fraction(4, 5), *([Fraction(91, 150)]*3))
    assert sum(w*q for w, q in zip(weights, altered)) / sum(weights) == Fraction(151, 225)


def check_negative_endpoint():
    effects = find_parent((0, 0, 0, 0), (0, 1, -1), 2)
    assert len(effects) == 9  # parity fixes this orbit's effects
    check_marginals(effects, (Fraction(-1, 2),)*4)


def check_face_and_slice():
    # The equal-weight winning branch has the same spectrum as the T=1 block.
    _, second, det = spectral_coefficients(weighted_matrix((0, 0, 1, 2), (1, 1, 1, 1)))
    assert (second, det) == (4, 1)
    cap = (1+3*sqrt(5))/4
    high, low = (1+3/sqrt(5))/4, 1/sqrt(5)
    assert abs(high+3*low-cap) < 1e-14
    assert abs(((4*high-1)/3)**2 + 4*low**2 - 1) < 1e-14
    assert Fraction(49, 25) > cap
    assert Fraction(7, 10) > high
    x, y = Fraction(7, 10), Fraction(2, 5)
    assert ((4*x-1)/3)**2 + 4*y**2 == 1
    u = Fraction(3, 2)
    a = (u**3-u-Fraction(1, 3))/(u**2-Fraction(1, 3))
    assert a == Fraction(37, 46)
    h = 1+u
    first, second, det = spectral_coefficients(weighted_matrix((0, 0, 0, 1), (a, 1, 1, 1)))
    assert h**3-first*h**2+second*h-det == 0
    assert first-h < h  # remaining eigenvalues are nonnegative
    p = (u**2-Fraction(1, 3))**2/(u**4+2*u/3+Fraction(1, 3))
    assert p * (3*u**2-1-2*a*u) == u**2-Fraction(1, 3)


if __name__ == "__main__":
    for check in (check_all_orbit_cubics, check_rational_parent,
                  check_negative_endpoint, check_face_and_slice):
        check()
        print(f"PASS {check.__name__}")
