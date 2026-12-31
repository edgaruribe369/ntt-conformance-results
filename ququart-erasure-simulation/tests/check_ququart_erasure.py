# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact finite checks for rank-two ququart measurement simulation."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, product
import unittest


@dataclass(frozen=True)
class Gaussian:
    """A Gaussian rational in real and imaginary coordinates."""

    real: F = F(0)
    imag: F = F(0)

    def __add__(self, other):
        return Gaussian(self.real + other.real, self.imag + other.imag)

    def __mul__(self, other):
        return Gaussian(self.real * other.real - self.imag * other.imag,
                        self.real * other.imag + self.imag * other.real)

    def conjugate(self):
        return Gaussian(self.real, -self.imag)

    def scale(self, factor):
        return Gaussian(factor * self.real, factor * self.imag)

    def norm_squared(self):
        return self.real**2 + self.imag**2


ZERO = Gaussian()
ONE = Gaussian(F(1))
MINUS_ONE = ONE.scale(-1)
I = Gaussian(F(0), F(1))
REAL_PHASES = (ONE, MINUS_ONE)
ROOTS = (*REAL_PHASES, I, I.scale(-1), Gaussian(F(3, 5), F(4, 5)))


def inner(left, right):
    return sum((x.conjugate() * y for x, y in zip(left, right)), ZERO)


def fourier_and_third(t, y, z):
    """Columns before normalization, after the identity basis."""
    a = tuple((ONE, ONE, ONE.scale(s), ONE.scale(s)) for s in (1, -1))
    b = tuple((ONE, MINUS_ONE, t.scale(s), t.scale(-s)) for s in (1, -1))
    c = tuple((ONE, ONE, y.scale(s), y.scale(-s)) for s in (1, -1))
    d = tuple((ONE, MINUS_ONE, z.scale(s), z.scale(s)) for s in (1, -1))
    return a + b, c + d


def triple_phases(fourier, third):
    """Return eight times each projector triple trace in cyclic order."""
    overlaps = tuple(tuple(inner(f, h).scale(F(1, 2)) for h in third)
                     for f in fourier)
    return {(r, f, h): fourier[f][r] * overlaps[f][h] * third[h][r].conjugate()
            for r, f, h in product(range(4), repeat=3)}


def outer(left, right, denominator=1):
    return tuple(tuple((x * y.conjugate()).scale(F(1, denominator)) for y in right)
                 for x in left)


def projector(vector, denominator=1):
    return outer(vector, vector, denominator)


def combine(*terms):
    return tuple(tuple(sum((matrix[i][j].scale(factor) for factor, matrix in terms), ZERO)
                       for j in range(4)) for i in range(4))


def multiply(left, right):
    return tuple(tuple(sum((x * y for x, y in zip(row, column)), ZERO)
                       for column in zip(*right)) for row in left)


def diagonal(entries):
    return tuple(tuple(ONE.scale(entries[i]) if i == j else ZERO for j in range(4))
                 for i in range(4))


def conjugate_by_signs(matrix, signs):
    return tuple(tuple(matrix[i][j].scale(signs[i] * signs[j]) for j in range(4))
                 for i in range(4))


def edge_vector(edge, phase, sign=1):
    left, right = edge
    return tuple(ONE if i == left else phase.scale(sign) if i == right else ZERO
                 for i in range(4))


def edge_projector(edge, phase, sign=1):
    return projector(edge_vector(edge, phase, sign), 2)


def trace(matrix):
    return sum((matrix[i][i] for i in range(4)), ZERO)


def pair_plane(p, q):
    return combine((F(4, 3), p), (F(4, 3), q),
                   (-F(4, 3), multiply(p, q)), (-F(4, 3), multiply(q, p)))


class QuquartErasureChecks(unittest.TestCase):
    def test_exact_continuous_family_phase_incidence(self):
        counts = set()
        for t, y, z in product(ROOTS, repeat=3):
            fourier, third = fourier_and_third(t, y, z)
            for basis in (fourier, third):
                for f, g in combinations(basis, 2):
                    self.assertEqual(inner(f, g), ZERO)
                self.assertTrue(all(inner(f, f) == ONE.scale(4) for f in basis))
            phases = triple_phases(fourier, third)
            self.assertTrue(all(p.norm_squared() == 1 for p in phases.values()))
            negative = [labels for labels, phase in phases.items() if phase == MINUS_ONE]
            blocks = Counter((r // 2, f // 2, h // 2) for r, f, h in negative)
            expected = {
                (1, 0, 0): y in REAL_PHASES,
                (1, 1, 1): (z * t.conjugate()) in REAL_PHASES,
                (0, 0, 1): z in REAL_PHASES,
                (0, 1, 0): (y * t.conjugate()) in REAL_PHASES,
            }
            self.assertEqual(blocks, {block: 4 for block, active in expected.items() if active})
            self.assertEqual(sum(blocks.values()), len(negative))
            counts.add(len(negative))
            for a, b in combinations(range(3), 2):
                self.assertEqual(len(negative), len({(u[a], u[b]) for u in negative}))
        self.assertEqual(counts, {0, 4, 8, 16})

    def test_extendible_and_reflection_histograms(self):
        extendible = triple_phases(*fourier_and_third(MINUS_ONE, I, I))
        reflection = triple_phases(*fourier_and_third(MINUS_ONE, ONE, ONE))
        self.assertEqual(Counter(extendible.values()), {ONE: 32, I: 16, I.scale(-1): 16})
        self.assertEqual(Counter(reflection.values()), {ONE: 48, MINUS_ONE: 16})
        for i, j in combinations(range(3), 2):
            incident = Counter((labels[i], labels[j]) for labels, phase in reflection.items()
                               if phase == MINUS_ONE)
            self.assertEqual(incident, {pair: 1 for pair in product(range(4), repeat=2)})

    def test_one_triangle_weighted_trace_certificate(self):
        triangle_reward, star_reward = F(2, 3), F(8, 9)
        weighted_star_norm = (1 + F(8, 9)) / 2
        star_to_star_overlap = F(4, 9)
        self.assertEqual((2 * star_reward - weighted_star_norm)**2,
                         weighted_star_norm**2 - star_to_star_overlap**2)
        self.assertGreaterEqual(weighted_star_norm, star_reward)
        self.assertGreaterEqual(1 - F(1, 4) / weighted_star_norm, triangle_reward)
        self.assertEqual((3 + F(8, 9)) / (6 * (triangle_reward + star_reward)), F(5, 12))

    def assert_twirl(self, eta, effects, contributions, phases):
        identity = diagonal((1, 1, 1, 1))
        sign_changes = tuple((1, *tail) for tail in product((1, -1), repeat=3))
        total = combine(*((F(1, 8), conjugate_by_signs(effect, signs))
                          for effect in effects for signs in sign_changes))
        self.assertEqual(total, identity)
        for edge, phase in phases.items():
            u, v = edge
            projection = edge_projector(edge, phase)
            for sign in (-1, 1):
                actual = combine(*(
                    (weights[edge] / 8, conjugate_by_signs(projection, signs))
                    for weights in contributions if edge in weights
                    for signs in sign_changes if signs[u] * signs[v] == sign
                ))
                expected = combine((eta, edge_projector(edge, phase, sign)))
                self.assertEqual(actual, expected)

    def assert_dominates_on_plane(self, effect, coefficient, projection, plane):
        residual = combine((1, effect), (-coefficient, projection))
        self.assertEqual(multiply(plane, residual), residual)
        first = trace(residual)
        second = trace(multiply(residual, residual))
        self.assertEqual(first.imag, 0)
        self.assertEqual(second.imag, 0)
        self.assertGreaterEqual(first.real, 0)
        self.assertGreaterEqual(first.real**2, second.real)

    def test_one_triangle_instrument_at_five_twelfths(self):
        eta = F(5, 12)
        triangle = {(0, 1): MINUS_ONE, (0, 2): MINUS_ONE, (1, 2): MINUS_ONE}
        star = {(0, 3): ONE, (1, 3): I, (2, 3): Gaussian(F(3, 5), F(4, 5))}
        phases = triangle | star
        for u, v, w in combinations(range(4), 3):
            flux = phases[u, v] * phases[v, w] * phases[u, w].conjugate()
            self.assertEqual(flux in REAL_PHASES, w < 3)
        projection = {edge: edge_projector(edge, phase) for edge, phase in phases.items()}
        triangle_plane = pair_plane(projection[0, 1], projection[0, 2])
        self.assertEqual(multiply(triangle_plane, triangle_plane), triangle_plane)
        for edge in triangle:
            self.assertEqual(multiply(triangle_plane, projection[edge]), projection[edge])
        resource = diagonal((1, 1, 1, F(8, 9)))
        weighted_norm = F(17, 18)
        root = F(5, 6)
        effects = [combine((2 * eta, triangle_plane))]
        contributions = [{edge: 2 * eta for edge in triangle}]
        for left, right in combinations(star, 2):
            p, q = projection[left], projection[right]
            # This is the weighted span projection pulled back by W^{-1/2}.
            pulled_back_span = combine(
                (weighted_norm / root**2, p), (weighted_norm / root**2, q),
                (-1 / root**2, multiply(multiply(p, resource), q)),
                (-1 / root**2, multiply(multiply(q, resource), p)),
            )
            difference = combine((1, p), (-1, q))
            self.assertEqual(multiply(multiply(pulled_back_span, resource),
                                      pulled_back_span), pulled_back_span)
            self.assertEqual(multiply(multiply(difference, resource), difference),
                             combine((root**2, pulled_back_span)))
            effect = combine((eta / 2, p), (eta / 2, q),
                             (eta * root / 2, pulled_back_span))
            self.assertEqual(tuple(effect[i][i] for i in range(4)),
                             tuple(ONE.scale(4 * eta / 5 if i == 3
                                             else 8 * eta / 15 if i in (left[0], right[0])
                                             else 0) for i in range(4)))
            effects.append(effect)
            contributions.append({left: eta, right: eta})
        self.assert_twirl(eta, effects, contributions, phases)

    def test_two_triangle_lower_certificate(self):
        eta = F(21, 50)
        common_edge, unused_edge = (0, 1), (2, 3)
        cross_edges = tuple(product((0, 1), (2, 3)))
        phases = {edge: MINUS_ONE for edge in (common_edge, *cross_edges)}
        phases[unused_edge] = I
        projection = {edge: edge_projector(edge, phase) for edge, phase in phases.items()}
        effects, contributions = [], []
        for a, b, c in combinations(range(4), 3):
            flux = phases[a, b] * phases[b, c] * phases[a, c].conjugate()
            self.assertEqual(flux in REAL_PHASES, b == 1)

        for outer_vertex in (2, 3):
            p = projection[common_edge]
            q = projection[0, outer_vertex]
            plane = pair_plane(p, q)
            self.assertEqual(multiply(plane, plane), plane)
            effect = combine((F(63, 100), plane), (-F(1, 10), p))
            weights = {common_edge: eta, (0, outer_vertex): F(1203, 2000),
                       (1, outer_vertex): F(1203, 2000)}
            for edge, coefficient in weights.items():
                self.assert_dominates_on_plane(effect, coefficient, projection[edge], plane)
            effects.append(effect)
            contributions.append(weights)

        u = edge_vector(unused_edge, phases[unused_edge])
        p = projection[unused_edge]
        for cross_edge in cross_edges:
            v = edge_vector(cross_edge, phases[cross_edge])
            gauge = inner(u, v).conjugate()
            v = tuple(gauge * entry for entry in v)
            self.assertEqual(inner(u, v), ONE)
            q = projection[cross_edge]
            effect = combine((F(23, 100), p), (F(26, 100), q),
                             (-F(7, 100), outer(u, v, 2)),
                             (-F(7, 100), outer(v, u, 2)))
            weights = {unused_edge: F(21, 100), cross_edge: F(477, 2000)}
            plane = pair_plane(p, q)
            self.assertEqual(multiply(plane, plane), plane)
            for edge, coefficient in weights.items():
                self.assert_dominates_on_plane(effect, coefficient, projection[edge], plane)
            effects.append(effect)
            contributions.append(weights)
        self.assert_twirl(eta, effects, contributions, phases)

    def test_two_triangle_upper_certificate(self):
        r, g = F(21, 8), F(29, 16)
        b, c = F(247, 100), F(49, 32)
        self.assertEqual((2*c - g)**2, g**2 - r**2 / 4)
        self.assertLessEqual(b, r)
        self.assertLessEqual(c, g)
        first = r**2 - (2*b - r)**2
        cross = 2*r*g - r**2 - 2*(2*b - r)*(2*c - g)
        second = g**2 - (2*c - g)**2
        self.assertEqual((first, cross, second), (F(7657, 5000), -F(253, 80), F(441, 256)))
        self.assertGreater(first, 0)
        self.assertLess(cross**2 - 4*first*second, 0)
        self.assertEqual((1 + r) / (b + 4*c), F(725, 1719))
        self.assertLess(F(5, 12), F(21, 50))
        self.assertLess(F(21, 50), F(725, 1719))
        self.assertLess(F(725, 1719), F(1, 2))


if __name__ == "__main__":
    unittest.main(verbosity=2)
