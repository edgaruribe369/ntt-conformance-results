# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact finite-field checks of the nested-erasure profile kernels."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import prod
import unittest


def gaussian(p, n, k):
    """Number of k-subspaces of an n-dimensional space over F_p."""
    if not 0 <= k <= n:
        return 0
    return (prod(p**n - p**i for i in range(k))
            // prod(p**k - p**i for i in range(k)))


def isotropic_count(p, half_dim, dimension):
    if not 0 <= dimension <= half_dim:
        return 0
    return (prod(p**(2 * half_dim - j) - p**j for j in range(dimension))
            // prod(p**dimension - p**j for j in range(dimension)))


def symplectic_order(p, half_dim):
    return prod(p**(2 * j - 1) * (p**(2 * j) - 1)
                for j in range(1, half_dim + 1))


def rank_probability(p, rows, columns, rank):
    if not 0 <= rank <= min(rows, columns):
        return Fraction(0)
    return Fraction(gaussian(p, columns, rank)
                    * prod(p**rows - p**i for i in range(rank)),
                    p**(rows * columns))


def backward_step(p, c, radical):
    """Condition on a c-space with known radical; add two constraints."""
    half_dim = (c - radical) // 2
    result = defaultdict(Fraction)
    for rank in range(min(2, c) + 1):
        d = c - rank
        prob_rank = rank_probability(p, 2, c, rank)
        normal_branches = gaussian(p, c, d)
        for meet in range(min(d, radical) + 1):
            projected_dim = d - meet
            lift_count = gaussian(p, radical, meet) * p**(projected_dim * (radical - meet))
            for projected_rad in range(projected_dim + 1):
                symplectic_dim = projected_dim - projected_rad
                if symplectic_dim % 2:
                    continue
                half_rank = symplectic_dim // 2
                if projected_rad + half_rank > half_dim:
                    continue
                residual = half_dim - projected_rad
                form_count = (symplectic_order(p, residual)
                              // (symplectic_order(p, half_rank)
                                  * symplectic_order(p, residual - half_rank)))
                numerator = lift_count * isotropic_count(p, half_dim, projected_rad) * form_count
                if numerator:
                    result[d, meet + projected_rad] += prob_rank * Fraction(numerator, normal_branches)
    return dict(result)


def forward_step(p, offset, c, radical):
    """Condition on the current (C,R); append two iid check columns."""
    result = defaultdict(Fraction)
    for rank in range(min(2, offset + c) + 1):
        increment = 2 - rank
        terminal_rad = {radical: Fraction(1)}
        for _ in range(increment):
            new_rad = defaultdict(Fraction)
            for r, prob in terminal_rad.items():
                zero = Fraction(1, p**r)
                new_rad[r + 1] += prob * zero
                if r:
                    new_rad[r - 1] += prob * (1 - zero)
            terminal_rad = new_rad
        prob_rank = rank_probability(p, offset + c, 2, rank)
        for r, prob in terminal_rad.items():
            result[c + increment, r] += prob_rank * prob
    return dict(result)


def rref(p, rows, columns):
    rows = [list(row) for row in rows]
    pivots = []
    for column in range(columns):
        start = len(pivots)
        pivot = next((i for i in range(start, len(rows))
                      if rows[i][column] % p), None)
        if pivot is None:
            continue
        rows[pivot], rows[start] = rows[start], rows[pivot]
        inverse = pow(rows[start][column], -1, p)
        rows[start] = [entry * inverse % p for entry in rows[start]]
        for i, row in enumerate(rows):
            if i != start:
                multiple = row[column]
                rows[i] = [(x - multiple * y) % p
                           for x, y in zip(row, rows[start])]
        pivots.append(column)
    return rows[:len(pivots)], pivots


def nullspace(p, rows, columns):
    reduced, pivots = rref(p, rows, columns)
    basis = []
    for column in range(columns):
        if column in pivots:
            continue
        vector = [0] * columns
        vector[column] = 1
        for row, pivot in zip(reduced, pivots):
            vector[pivot] = -row[column] % p
        basis.append(vector)
    return basis


def gram_profile(p, basis, gram):
    paired = [
        [sum(left[i] * gram[i][j] * right[j]
             for i in range(len(gram)) for j in range(len(gram))) % p
         for right in basis] for left in basis
    ]
    dimension = len(basis)
    return dimension, dimension - len(rref(p, paired, dimension)[1])


def canonical_alt(c, radical):
    gram = [[0] * c for _ in range(c)]
    for i in range(0, c - radical, 2):
        gram[i][i + 1] = 1
        gram[i + 1][i] = -1
    return gram


def all_alt(p, c):
    positions = tuple(combinations(range(c), 2))
    for values in product(range(p), repeat=len(positions)):
        gram = [[0] * c for _ in range(c)]
        for (i, j), value in zip(positions, values):
            gram[i][j], gram[j][i] = value, -value % p
        yield gram


def conditional_alt_nullity(p, c, r):
    if not 0 <= r <= c or (c - r) % 2:
        return Fraction(0)
    rank = c - r
    full_order = prod(p**rank - p**i for i in range(rank))
    nondeg_forms = full_order // symplectic_order(p, rank // 2)
    return Fraction(gaussian(p, c, r) * nondeg_forms, p**(c * (c - 1) // 2))


def normalized_weights(p, offset, c, r):
    """Limiting profile mass divided by Q_inf (which cancels)."""
    q = Fraction(1, p)
    if c < max(0, -offset):
        return Fraction(0)
    denominator = prod((1 - q**i) for i in range(1, c + 1))
    denominator *= prod((1 - q**i) for i in range(1, c + offset + 1))
    return q**(c * (c + offset)) / denominator * conditional_alt_nullity(p, c, r)


class NestedErasureChecks(unittest.TestCase):
    def test_backward_kernel_against_all_constraint_matrices(self):
        for p, max_dimension in ((2, 5), (3, 3)):
            for c in range(max_dimension + 1):
                for radical in range(c % 2, c + 1, 2):
                    gram = canonical_alt(c, radical)
                    found = Counter()
                    for entries in product(range(p), repeat=2*c):
                        basis = nullspace(p, (entries[:c], entries[c:]), c)
                        found[gram_profile(p, basis, gram)] += 1
                    observed = {profile: Fraction(count, p**(2*c))
                                for profile, count in found.items()}
                    self.assertEqual(backward_step(p, c, radical), observed)

    def test_radical_extension_against_all_alternating_rows(self):
        for p, c in ((2, 4), (3, 3)):
            for radical in range(c % 2, c + 1, 2):
                base = canonical_alt(c, radical)
                counts = Counter()
                for entries in product(range(p), repeat=c):
                    gram = [row + [value] for row, value in zip(base, entries)]
                    gram.append([(-val) % p for val in entries] + [0])
                    new_rank = len(rref(p, gram, c + 1)[1])
                    counts[c + 1 - new_rank] += 1
                self.assertEqual(counts[radical + 1], p**(c - radical))
                if radical:
                    self.assertEqual(counts[radical - 1], p**c - p**(c - radical))
                self.assertEqual(sum(counts.values()), p**c)

    def test_iid_forward_and_uniform_form_reversal_agree_jointly(self):
        for p, offset in product((2, 3), range(-3, 4)):
            for c in range(max(0, -offset), 5):
                for radical in range(c % 2, c + 1, 2):
                    early = normalized_weights(p, offset, c, radical)
                    forward = forward_step(p, offset, c, radical)
                    self.assertEqual(sum(forward.values()), 1)
                    for (later_c, later_r), prob in forward.items():
                        later = normalized_weights(p, offset - 2, later_c, later_r)
                        reverse = backward_step(p, later_c, later_r)
                        self.assertEqual(early * prob, later * reverse[c, radical])

    def test_two_reverse_steps_with_common_form(self):
        p, c = 2, 3
        for radical in (1, 3):
            gram = canonical_alt(c, radical)
            found = Counter()
            for entries in product(range(p), repeat=4*c):
                rows = [entries[i*c:(i + 1)*c] for i in range(4)]
                middle = gram_profile(p, nullspace(p, rows[:2], c), gram)
                early = gram_profile(p, nullspace(p, rows, c), gram)
                found[middle, early] += 1
            expected = {}
            for middle, prob_middle in backward_step(p, c, radical).items():
                for early, prob_early in backward_step(p, *middle).items():
                    expected[middle, early] = prob_middle * prob_early
            actual = {profiles: Fraction(count, p**(4*c))
                      for profiles, count in found.items()}
            self.assertEqual(actual, expected)


    def test_forward_kernel_against_finite_iid_check_matrix_model(self):
        p, s, original_rows, final_rows = 2, 2, 2, 4
        actual = defaultdict(Fraction)
        for entries in product(range(p), repeat=s*final_rows):
            transpose = [entries[i*final_rows:(i + 1)*final_rows] for i in range(s)]
            final_basis = nullspace(p, transpose, final_rows)
            c = len(final_basis)
            earlier_constraints = [[column[j] for column in final_basis]
                                   for j in range(original_rows, final_rows)]
            earlier_basis = nullspace(p, earlier_constraints, c)
            final_coordinates = [[int(i == j) for j in range(c)] for i in range(c)]
            weight = Fraction(1, p**(s*final_rows + c*(c - 1)//2))
            for gram in all_alt(p, c):
                early = gram_profile(p, earlier_basis, gram)
                late = gram_profile(p, final_coordinates, gram)
                actual[early, late] += weight

        expected = {}
        for c in range(original_rows + 1):
            rank_prob = rank_probability(p, s, original_rows, original_rows - c)
            for r in range(c % 2, c + 1, 2):
                initial = rank_prob * conditional_alt_nullity(p, c, r)
                for later, transition in forward_step(p, s-original_rows, c, r).items():
                    expected[(c, r), later] = initial * transition
        self.assertEqual(actual, expected)

    def test_binary_first_failure_at_even_critical_offset(self):
        step = forward_step(2, 2, 0, 0)
        self.assertEqual(step, {(0, 0): Fraction(3, 8), (1, 1): Fraction(9, 16),
                                (2, 0): Fraction(1, 32), (2, 2): Fraction(1, 32)})
        fail = 1 - step[0, 0]
        self.assertEqual(step[1, 1] / fail, Fraction(9, 10))
        self.assertEqual(step[2, 0] / fail, Fraction(1, 20))
        self.assertEqual(step[2, 2] / fail, Fraction(1, 20))



    def test_overlapping_choices_use_the_same_alternating_form(self):
        for p in (2, 3):
            c = 2
            lines = Counter()
            full_rank_matrices = 0
            for entries in product(range(p), repeat=2*c):
                basis = nullspace(p, (entries[:c], entries[c:]), c)
                if not basis:
                    full_rank_matrices += 1
                if len(basis) == 1:
                    lines[tuple(basis[0])] += 1
            self.assertEqual(len(lines), p + 1)
            jointly_noncommuting = 0
            gram_count = 0
            for gram in all_alt(p, c):
                gram_count += 1
                for left, right in product(lines, repeat=2):
                    pairing = sum(left[i] * gram[i][j] * right[j]
                                  for i in range(c) for j in range(c)) % p
                    if pairing:
                        jointly_noncommuting += lines[left] * lines[right]
            self.assertEqual(Fraction(jointly_noncommuting,
                                      gram_count * sum(lines.values())**2),
                             Fraction(p - 1, p + 1))
            self.assertEqual(Fraction(full_rank_matrices, p**(2*c)),
                             rank_probability(p, 2, 2, 2))

        p = 2
        conditional_perfect = {
            c: rank_probability(p, 2, c, c) for c in range(3)
        }
        codimension_weight = {
            c: sum(normalized_weights(p, 0, c, r) for r in range(c + 1))
            for c in range(3)
        }
        marginal = sum(codimension_weight[c] * conditional_perfect[c] for c in range(3))
        joint = sum(codimension_weight[c] * conditional_perfect[c]**2 for c in range(3))
        self.assertEqual(marginal, Fraction(8, 3))
        self.assertEqual(joint, Fraction(35, 16))

    def test_first_failure_skip_probability_euler_product(self):
        for p in (2, 3, 5):
            x = Fraction(1, p)
            order = 48
            partial_q = [Fraction(1)]
            for index in range(1, order + 1):
                partial_q.append(partial_q[-1] * (1 - x**index))
            ratio = prod((1 - x**j) / (1 + x**j) for j in range(2, order + 1))
            for parity in (0, 1):
                direct = partial_q[-1] * sum(x**(2*m) / partial_q[m]
                                             for m in range(parity, 16, 2))
                closed = (1 - x) * (1 + (-1)**parity * ratio) / 2
                # Q_m >= (1-x)(1-x^2)(1-sum_{j>=3}x^j) > 1/4.
                self.assertGreater((1-x)*(1-x*x)*(1-x**3/(1-x)), Fraction(1, 4))
                tail = (4*x**32/(1-x*x)
                        + 4*x**(order+1)/((1-x)*(1-x*x))
                        + 2*x**(order+1)/(1-x))
                self.assertLess(abs(direct - closed) + tail, Fraction(1, 10**8))


if __name__ == "__main__":
    unittest.main(verbosity=2)
