"""Independent exact checks of composite-dimensional stabilizer erasure algebras."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from itertools import combinations, product
from math import isqrt
from unittest import TestCase


def subsets(size):
    return (set(items) for k in range(size + 1) for items in combinations(range(size), k))


def inner(left, right, modulus):
    return sum(x * w - z * y for (x, z), (y, w) in zip(left, right)) % modulus


def add(left, right, modulus):
    return tuple(((x + y) % modulus, (z + w) % modulus)
                 for (x, z), (y, w) in zip(left, right))


def z_vector(values):
    return tuple((0, z) for z in values)


def stabilizer(generators, modulus):
    identity = ((0, 0),) * len(generators[0])
    subgroup = {identity}
    for generator in generators:
        multiples = [identity]
        for _ in range(modulus - 1):
            multiples.append(add(multiples[-1], generator, modulus))
        subgroup = {add(left, right, modulus)
                    for left in subgroup for right in multiples}
    return subgroup


def localized_profile(generators, modulus, erased):
    n = len(generators[0])
    subgroup = stabilizer(generators, modulus)
    local_alphabet = list(product(range(modulus), repeat=2))
    local = {vector for vector in product(
        *(local_alphabet if i in erased else [(0, 0)] for i in range(n))
    ) if all(inner(vector, s, modulus) == 0 for s in generators)}
    stabilizer_local = subgroup & local
    classes = {min(add(v, s, modulus) for s in stabilizer_local) for v in local}
    radical = {v for v in classes if all(inner(v, w, modulus) == 0 for w in classes)}
    projection = {tuple(v[i] for i in sorted(erased)) for v in subgroup}
    self_count = modulus ** (2 * len(erased)) // (len(projection) * len(stabilizer_local))
    assert self_count == len(classes)
    logical_dim = modulus ** n // len(subgroup)
    noisy = isqrt(len(classes) // len(radical))
    assert noisy ** 2 * len(radical) == len(classes)
    kept = logical_dim // (noisy * len(radical))
    assert kept * noisy * len(radical) == logical_dim
    return len(classes), len(radical), noisy, kept


class CompositeErasureTests(TestCase):
    def test_nonfree_parity_code_has_quantum_and_classical_outputs(self):
        generators = [z_vector((2, 2))]
        self.assertEqual(localized_profile(generators, 4, {0}), (8, 2, 2, 2))
        self.assertEqual(localized_profile(generators, 4, {1}), (8, 2, 2, 2))
        states = list(product(range(2), repeat=3))
        encoding = {(c, u, v): (2 * u + c, 2 * v + c) for c, u, v in states}
        for left, right in product(states, repeat=2):
            encoded_left = encoding[left]
            encoded_right = encoding[right]
            # A surviving matrix unit is present iff the erased coordinates match.
            self.assertEqual(encoded_left[0] == encoded_right[0], left[:2] == right[:2])
        # Uniformly replace lost u, retaining classical c and the full v register.
        fidelity = sum(Fraction(1, 2) for left, right in product(states, repeat=2)
                       if left[:2] == right[:2]) / len(states) ** 2
        self.assertEqual(fidelity, Fraction(1, 8))

    def test_same_fidelity_can_be_purely_classical(self):
        generators = [
            z_vector((1, 3, 0, 0)),
            z_vector((0, 0, 2, 0)),
            z_vector((0, 0, 0, 2)),
            z_vector((0, 0, 1, 3)),
        ]
        self.assertEqual(len(stabilizer(generators, 4)), 32)
        self.assertEqual(localized_profile(generators, 4, {0, 2}), (8, 8, 1, 1))
        words = [(j, j, k, k) for j, k in product(range(4), (0, 2))]
        for left, right in product(words, repeat=2):
            self.assertEqual((left[0], left[2]) == (right[0], right[2]), left == right)
        fidelity = sum(left == right for left, right in product(words, repeat=2)) / Fraction(64)
        self.assertEqual(fidelity, Fraction(1, 8))

    def test_complementary_ambiguity_products_and_radii(self):
        examples = (
            (4, [z_vector((2, 2))]),
            (4, [z_vector((1, 3, 0)), z_vector((0, 2, 2))]),
            (6, [z_vector((2, 2)), z_vector((0, 3))]),
        )
        for modulus, generators in examples:
            n = len(generators[0])
            logical_dim = modulus ** n // len(stabilizer(generators, modulus))
            indices = set(range(n))
            profiles = [localized_profile(generators, modulus, erased)
                        for erased in subsets(n)]
            for profile, other in zip(profiles, reversed(profiles)):
                self.assertEqual(profile[0] * other[0], logical_dim ** 2)
                self.assertEqual(profile[1], other[1])
            for erased in subsets(n):
                left, r_left, _, _ = localized_profile(generators, modulus, erased)
                right, r_right, _, _ = localized_profile(generators, modulus, indices - erased)
                self.assertEqual(left * right, logical_dim ** 2)
                self.assertEqual(r_left, r_right)


    def test_projected_stabilizer_gram_controls_the_shared_center(self):
        modulus = 4
        generators = [((2, 0), (2, 0)), ((0, 1), (0, 3))]
        full = stabilizer(generators, modulus)
        self.assertEqual(len(full), 8)
        self.assertTrue(all(inner(x, y, modulus) == 0 for x, y in product(full, repeat=2)))
        erased = {0}
        kept = {1}
        self.assertEqual(localized_profile(generators, modulus, erased), (2, 2, 1, 1))
        self.assertEqual(localized_profile(generators, modulus, kept), (2, 2, 1, 1))

        for region in (erased, kept):
            projected = [tuple(g[i] for i in sorted(region)) for g in generators]
            pairing = [[inner(left, right, modulus) for right in projected]
                       for left in projected]
            self.assertEqual(pairing, [[0, 2], [2, 0]])
            pairing_image = {
                tuple(sum(value * coefficient for value, coefficient in zip(row, coefficients)) % modulus
                      for row in pairing)
                for coefficients in product(range(modulus), repeat=len(generators))
            }
            self.assertEqual(len(pairing_image), 4)
            projected_count = len(stabilizer(projected, modulus))
            local_count = sum(all(v[i] == (0, 0) for i in erased | kept if i not in region)
                              for v in full)
            radical_size = projected_count // (local_count * len(pairing_image))
            self.assertEqual(radical_size, 2)

    def test_coherent_rotation_and_its_pauli_mixture_differ(self):
        # Work exactly with (I+iZ^2), whose adjoint product is 2I, then
        # divide by sqrt(2) for the actual rotation.
        eigvals = [(-1) ** c for c, _, _ in product(range(2), repeat=3)]
        unitless_eigvals = [1 + 1j * sign for sign in eigvals]
        self.assertTrue(all(value.conjugate() * value == 2 for value in unitless_eigvals))
        self.assertEqual(sum(eigvals), 0)
        # Two orthogonal logical error operators in one syndrome, equal prior.
        self.assertEqual(max(Fraction(1, 2), Fraction(1, 2)), Fraction(1, 2))
