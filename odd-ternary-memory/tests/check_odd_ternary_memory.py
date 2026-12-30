# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact phase and quadratic-form checks for the ternary memory of size 12."""

from itertools import product
import unittest


P = 3
GROUP = tuple(product(range(6), range(2)))
SIZE = len(GROUP)
FORM_PHASE = {(4, 2, 6): 0, (6, 4, 2): 1, (2, 6, 4): 2}
WORDS = ("011022101000", "020211022000", "001001220101")


def word_table(word):
    return dict(zip(GROUP, map(int, word)))


def group_add(left, right):
    return (left[0] + right[0]) % 6, (left[1] + right[1]) % 2


def group_subtract(left, right):
    return (left[0] - right[0]) % 6, (left[1] - right[1]) % 2


def shift_counts(left, right, shift):
    """Count ternary exponent differences, retaining their signs."""
    counts = [0, 0, 0]
    for point in GROUP:
        exponent = (right[group_add(point, shift)] - left[point]) % P
        counts[exponent] += 1
    return tuple(counts)


def circulant(word, factor=1):
    exponents = word_table(word)
    return [[factor * exponents[group_subtract(y, x)] % P
             for y in GROUP] for x in GROUP]


def transpose(matrix):
    return [list(column) for column in zip(*matrix)]


def identity(size):
    return [[int(row == col) for col in range(size)] for row in range(size)]


def multiply(left, right):
    columns = transpose(right)
    return [[sum(a * b for a, b in zip(row, col)) % P for col in columns]
            for row in left]


def diagonalization(matrix):
    """Return congruence pivots over F3, skipping the final radical."""
    active = [row[:] for row in matrix]
    diagonal = []
    while active:
        size = len(active)
        pivot = next((i for i in range(size) if active[i][i]), None)
        if pivot is None:
            pair = next(((i, j) for i in range(size) for j in range(i + 1, size)
                         if active[i][j]), None)
            if pair is None:
                break
            pivot, partner = pair
            # Replace the pivot coordinate with e_pivot + e_partner.
            for col in range(size):
                active[pivot][col] = (active[pivot][col] + active[partner][col]) % P
            for row in range(size):
                active[row][pivot] = (active[row][pivot] + active[row][partner]) % P
        value = active[pivot][pivot]
        diagonal.append(value)
        inverse = pow(value, -1, P)
        keep = [i for i in range(size) if i != pivot]
        active = [[(active[i][j] - active[i][pivot] * inverse * active[pivot][j]) % P
                   for j in keep] for i in keep]
    return diagonal


def form_invariants(matrix):
    """Return the rank and the exponent of i in the quotient Gauss phase."""
    pivots = diagonalization(matrix)
    return len(pivots), (len(pivots) + 2 * pivots.count(2)) % 4


def elimination_rank(matrix):
    """Standard row rank, used on cross blocks and their restrictions."""
    active = [row[:] for row in matrix]
    rank = 0
    for col in range(len(active[0])):
        pivot = next((i for i in range(rank, len(active)) if active[i][col]), None)
        if pivot is None:
            continue
        active[pivot], active[rank] = active[rank], active[pivot]
        inverse = pow(active[rank][col], -1, P)
        for i in range(rank + 1, len(active)):
            multiplier = inverse * active[i][col] % P
            active[i] = [(a - multiplier * b) % P
                         for a, b in zip(active[i], active[rank])]
        rank += 1
    return rank


def baseline_labels():
    form = [[1 if i == j else 2 for j in range(SIZE)] for i in range(SIZE)]
    inverse = [[0 if i == j else 1 for j in range(SIZE)] for i in range(SIZE)]
    first, second, third = (circulant(word, factor)
                            for word, factor in zip(WORDS, (1, 1, 2)))
    labels = (
        identity(SIZE),
        multiply(transpose(first), inverse),
        multiply(transpose(second), inverse),
    )
    return form, inverse, labels, (first, second, third)


def bilinear(form, left, right):
    return sum(left_i * coef * right_j
               for left_i, row in zip(left, form)
               for coef, right_j in zip(row, right)) % P


def gram(form, labels):
    return [[bilinear(form, left, right) for right in labels] for left in labels]


class OddTernaryMemoryChecks(unittest.TestCase):
    def test_phase_sign_and_exact_unitarity(self):
        f, g, h = map(word_table, WORDS)
        for term in (f, g, h):
            self.assertEqual(shift_counts(term, term, (0, 0)), (12, 0, 0))
            for shift in GROUP[1:]:
                self.assertEqual(shift_counts(term, term, shift), (4, 4, 4))
        # In the basis (1, omega), -i*sqrt(12) = -2-4*omega.
        for shift in GROUP:
            counts = shift_counts(f, g, shift)
            exponent = h[shift]
            self.assertEqual(FORM_PHASE[counts], exponent)
            signed_coefficients = (counts[0] - counts[2], counts[1] - counts[2])
            expected = ((-2, -4), (4, 2), (-2, 2))
            self.assertEqual(signed_coefficients, expected[exponent])

    def test_rank_twelve_baseline(self):
        form, inverse, labels, cross = baseline_labels()
        self.assertEqual(multiply(form, inverse), identity(SIZE))
        self.assertEqual(form_invariants(form), (12, 0))
        for vectors in labels:
            self.assertEqual(gram(form, vectors), form)
        for (i, j), block in zip(((0, 1), (0, 2), (1, 2)), cross):
            actual = multiply(multiply(labels[i], form), transpose(labels[j]))
            self.assertEqual(actual, block)
            self.assertEqual(elimination_rank(block), SIZE)

    def test_constant_gauge_realization_in_thirteen_coordinates(self):
        form, _, labels, cross = baseline_labels()
        ambient = [row + [0] for row in form] + [[0] * SIZE + [2]]
        self.assertEqual(form_invariants(ambient), (13, 3))
        unit = [1] * SIZE
        shifted = []
        for vectors, rho in zip(labels, (2, 2, 1)):
            self.assertEqual({bilinear(form, row, unit) for row in vectors}, {rho})
            translation = pow(rho, -1, P)
            changed = [[(value + translation) % P for value in row] + [0]
                       for row in vectors]
            self.assertEqual(len(set(map(tuple, changed))), SIZE)
            self.assertEqual({bilinear(ambient, row, row) for row in changed}, {0})
            shifted.append(changed)
        for (i, j), delta, block in zip(((0, 1), (0, 2), (1, 2)),
                                        (2, 1, 1), cross):
            actual = multiply(multiply(shifted[i], ambient), transpose(shifted[j]))
            self.assertEqual(actual, [[(value + delta) % P for value in row]
                                      for row in block])
        self.assertEqual((2 * (1 - 2)) % P, 1)

    def test_ungauged_rank_thirteen_has_opposite_phase(self):
        form, _, labels, _ = baseline_labels()
        flat = [row for setting in labels for row in setting]
        candidate = gram(form, flat)
        for i, j in product(range(SIZE * 3), repeat=2):
            if i // SIZE == j // SIZE:
                candidate[i][j] = (candidate[i][j] - 1) % P
        self.assertEqual({candidate[i][i] for i in range(3 * SIZE)}, {0})
        self.assertEqual(form_invariants(candidate), (13, 1))

    def test_nonisotropic_labels_realize_eleven_coordinates(self):
        form, _, labels, cross = baseline_labels()
        unit = [1] * SIZE
        dual = [0] + [1] * (SIZE - 1)
        self.assertEqual(bilinear(form, unit, unit), 0)
        self.assertEqual(bilinear(form, dual, dual), 0)
        self.assertEqual(bilinear(form, unit, dual), 1)
        projected = []
        rephases = []
        for setting, (vectors, rho) in enumerate(zip(labels, (2, 2, 1))):
            block = []
            gauges = []
            for vector in vectors:
                coefficient = bilinear(form, vector, dual)
                residual = [(v - coefficient * w - rho * t) % P
                            for v, w, t in zip(vector, unit, dual)]
                self.assertEqual(bilinear(form, residual, unit), 0)
                self.assertEqual(bilinear(form, residual, dual), 0)
                self.assertEqual(bilinear(form, residual, residual),
                                 (1 - 2 * rho * coefficient) % P)
                block.append(residual)
                gauges.append((2 * coefficient if setting == 0 else
                               int(setting == 2) - 2 * coefficient) % P)
            self.assertEqual(len(set(map(tuple, block))), SIZE)
            projected.append(block)
            rephases.append(gauges)
        reduced = gram(form, [vector for vectors in projected for vector in vectors])
        self.assertEqual(form_invariants(reduced), (10, 0))
        # A perpendicular line with coefficient two supplies the required -i.
        ambient = [row + [0] for row in reduced] + [[0] * (SIZE * 3) + [2]]
        self.assertEqual(form_invariants(ambient), (11, 3))
        for (i, j), original in zip(((0, 1), (0, 2), (1, 2)), cross):
            for a, b in product(range(SIZE), repeat=2):
                left = projected[i][a]
                right = projected[j][b]
                if i == 1:
                    difference = [(y - x) % P for x, y in zip(left, right)]
                    actual = -bilinear(form, difference, difference)
                    exponent = original[a][b] * 2
                else:
                    actual = bilinear(form, left, right)
                    if j == 2:
                        actual += bilinear(form, left, left)
                    exponent = original[a][b]
                self.assertEqual(actual % P,
                                 (exponent + rephases[j][b] - rephases[i][a]) % P)

    def test_rephasing_lower_bound_invariants(self):
        _, _, _, (first, second, third) = baseline_labels()
        self.assertEqual(tuple(sum(block[0]) % P for block in (first, second, third)),
                         (2, 1, 1))
        # The rows e_i-e_(12) form a basis for the zero-sum coefficient space.
        subtraction = [row + [P - 1] for row in identity(SIZE - 1)]
        for block in (first, second, third):
            restricted = multiply(multiply(subtraction, block), transpose(subtraction))
            self.assertEqual(elimination_rank(restricted), 10)
        for total in range(P):
            pairs = ((2 - total, 1 - total), (2 + total, 1 - 2 * total),
                     (1 + total, 1 + 2 * total))
            for pair in pairs:
                self.assertNotEqual(tuple(value % P for value in pair), (0, 0))


if __name__ == "__main__":
    unittest.main(verbosity=2)
