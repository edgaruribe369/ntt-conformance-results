# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact checks for finite conditioned stabilizer erasure borders."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import prod
import unittest


def rref(p, vectors, width):
    rows = [list(vector) for vector in vectors]
    pivots = []
    for col in range(width):
        next_row = len(pivots)
        pivot = next((i for i in range(next_row, len(rows)) if rows[i][col] % p), None)
        if pivot is None:
            continue
        rows[next_row], rows[pivot] = rows[pivot], rows[next_row]
        scale = pow(rows[next_row][col] % p, -1, p)
        row = [scale * val % p for val in rows[next_row]]
        rows[next_row] = row
        for i, other in enumerate(rows):
            if i != next_row and other[col]:
                multiple = other[col]
                rows[i] = [(value - multiple * selected) % p
                           for value, selected in zip(other, row)]
        pivots.append(col)
    return rows[:len(pivots)], pivots


def rank(p, vectors, width):
    return len(rref(p, vectors, width)[1])


def nullspace(p, vectors, width):
    rows, pivots = rref(p, vectors, width)
    for free in range(width):
        if free in pivots:
            continue
        vector = [0] * width
        vector[free] = 1
        for row, pivot in zip(rows, pivots):
            vector[pivot] = -row[free] % p
        yield tuple(vector)


def pairing(p, left, right):
    return sum(left[j] * right[j + 1] - left[j + 1] * right[j]
               for j in range(0, len(left), 2)) % p


def gram(p, columns):
    return [[pairing(p, left, right) for right in columns] for left in columns]


def alt(p, dimension, radical):
    matrix = [[0] * dimension for _ in range(dimension)]
    for j in range(radical, dimension, 2):
        matrix[j][j + 1], matrix[j + 1][j] = 1, p - 1
    return matrix


def alt_subspace_rank(p, basis, form):
    return rank(p, [
        [sum(x * form[i][j] * y for i, x in enumerate(left)
             for j, y in enumerate(right)) % p for right in basis]
        for left in basis
    ], len(basis))


def gaussian(p, n, k):
    if not 0 <= k <= n:
        return 0
    return prod(p**n - p**i for i in range(k)) // prod(p**k - p**i for i in range(k))


def embedding_count(p, ambient_half, dimension, radical):
    half_rank = (dimension - radical) // 2
    if (dimension - radical) % 2 or half_rank + radical > ambient_half:
        return 0
    pair_count = prod((p**(2 * (ambient_half - j)) - 1) * p**(2 * (ambient_half - j) - 1)
                      for j in range(half_rank))
    radical_count = prod(p**(2 * (ambient_half - half_rank) - j) - p**j
                         for j in range(radical))
    return pair_count * radical_count


def border_completion(p, envelope_half, optional_sites, form, border_columns):
    dimension = len(form)
    border_gram = gram(p, border_columns)
    residual = [[(form[i][j] - border_gram[i][j]) % p for j in range(dimension)]
                for i in range(dimension)]
    radical = dimension - rank(p, residual, dimension)
    tail_rows = [list(row) for row in zip(*border_columns)]
    intersection = dimension - rank(p, residual + tail_rows, dimension)
    return sum(
        gaussian(p, radical - intersection, h) * p**(h * intersection)
        * embedding_count(p, envelope_half - optional_sites, dimension - h, radical - h)
        for h in range(radical - intersection + 1)
    )


def columns(p, coordinates, dimension):
    for values in product(range(p), repeat=coordinates * dimension):
        yield tuple(values[j * coordinates:(j + 1) * coordinates] for j in range(dimension))


def profile_of_flag(p, quotient_dimension, quotient_spaces, form):
    bases = [rref(p, space, quotient_dimension)[0] for space in quotient_spaces]
    shape = tuple((len(basis), len(basis) - alt_subspace_rank(p, basis, form)) for basis in bases)
    meets = tuple(len(left) + len(right) - rank(p, left + right, quotient_dimension)
                  for left, right in combinations(bases, 2))
    return shape, meets


def projected_flag(p, i, form, border_columns, sets):
    dimension = len(form)
    spaces = []
    tail_rows = tuple(zip(*border_columns))
    for selected in sets:
        constraints = [row for j, row in enumerate(tail_rows) if j // 2 not in selected]
        spaces.append([vector[i:] for vector in nullspace(p, constraints, dimension)])
    quotient_form = [row[i:] for row in form[i:]]
    return profile_of_flag(p, dimension - i, spaces, quotient_form)


def subspaces(p, width, dimension):
    for pivots in combinations(range(width), dimension):
        free = [(i, j) for i, pivot in enumerate(pivots)
                for j in range(pivot + 1, width) if j not in pivots]
        for entries in product(range(p), repeat=len(free)):
            rows = [[int(j == pivot) for j in range(width)] for pivot in pivots]
            for (i, j), value in zip(free, entries):
                rows[i][j] = value
            yield rows


def linear_combination(p, vectors, coefficients, width):
    return tuple(sum(coefficient * vector[j] for coefficient, vector in zip(coefficients, vectors)) % p
                 for j in range(width))


def supported_centralizer(p, stabilizers, coordinates, envelope_width):
    restricted = [[row[j] for j in coordinates] for row in stabilizers]
    constraints = [[(-row[j + 1] if j % 2 == 0 else row[j - 1]) % p
                    for j in range(len(coordinates))] for row in restricted]
    for short in nullspace(p, constraints, len(coordinates)):
        vector = [0] * envelope_width
        for index, value in zip(coordinates, short):
            vector[index] = value
        yield vector


def quotient_vector(p, vector, denominators, pivots):
    out = list(vector)
    for row, pivot in zip(denominators, pivots):
        scalar = out[pivot]
        out = [(x - scalar * y) % p for x, y in zip(out, row)]
    return out


def direct_stabilizer_counts(p, e, f, s, sets):
    """Enumerate physical stabilizers, independently forming each quotient flag."""
    envelope_width = 2 * e
    full_width = 2 * (e + f)
    symplectic = [[0] * envelope_width for _ in range(envelope_width)]
    for j in range(0, envelope_width, 2):
        symplectic[j][j + 1], symplectic[j + 1][j] = 1, p - 1
    outcomes = defaultdict(Counter)
    for stabilizers in subspaces(p, full_width, s):
        if any(pairing(p, a, b) for a, b in combinations(stabilizers, 2)):
            continue
        outside_rows = [[row[j] for row in stabilizers] for j in range(envelope_width, full_width)]
        supported_coefficients = nullspace(p, outside_rows, s)
        local = [linear_combination(p, stabilizers, coeff, envelope_width)
                 for coeff in supported_coefficients]
        local_basis, pivots = rref(p, local, envelope_width)
        i = len(local_basis)
        if not i:
            continue
        quotient_spaces = []
        for selected in sets:
            coordinates = [2 * j + component for j in selected for component in range(2)]
            logical = supported_centralizer(p, stabilizers, coordinates, envelope_width)
            quotient_spaces.append([quotient_vector(p, v, local_basis, pivots) for v in logical])
        signature = profile_of_flag(p, envelope_width, quotient_spaces, symplectic)
        c, r = signature[0][-1]
        outcomes[i, c, r][signature] += 1
    return outcomes


def iid_reverse_row(p, state):
    j, c, r = state
    candidate = {
        (j - 1, c, r): 1 - Fraction(1, p**j),
        state: Fraction(1, p**(j + c)),
        (j, c - 1, r - 1): Fraction(1, p**j) * (1 - Fraction(1, p**r)),
        (j, c - 1, r + 1): Fraction(1, p**j) * (Fraction(1, p**r) - Fraction(1, p**c)),
    }
    return {key: prob for key, prob in candidate.items() if prob}


class ConditionedBorderChecks(unittest.TestCase):
    def test_finite_border_completions_against_all_full_embeddings(self):
        for p, e, d, dimension, radical in ((2, 2, 1, 3, 1), (2, 2, 2, 2, 2),
                                             (3, 2, 1, 2, 0), (3, 2, 1, 2, 2)):
            with self.subTest(p=p, e=e, d=d, dimension=dimension, radical=radical):
                expected_form = alt(p, dimension, radical)
                finite = Counter()
                for frame in columns(p, 2 * e, dimension):
                    if gram(p, frame) == expected_form and rank(p, frame, 2 * e) == dimension:
                        finite[tuple(col[2 * (e - d):] for col in frame)] += 1
                for border in columns(p, 2 * d, dimension):
                    self.assertEqual(finite[border],
                                     border_completion(p, e, d, expected_form, border))
                self.assertEqual(sum(finite.values()), embedding_count(p, e, dimension, radical))

    def test_all_conditional_flags_in_exhaustive_stabilizer_ensemble(self):
        p, e, f, s = 2, 2, 1, 2
        sets = ((), (0,), (1,), (0, 1))
        actual = direct_stabilizer_counts(p, e, f, s, sets)
        self.assertIn((1, 1, 1), actual)
        self.assertIn((1, 2, 0), actual)
        for (i, c, r), observed in actual.items():
            with self.subTest(i=i, c=c, r=r):
                form = alt(p, i + c, i + r)
                predicted = Counter()
                for border in columns(p, 2 * e, i + c):
                    weight = border_completion(p, e, e, form, border)
                    if weight:
                        predicted[projected_flag(p, i, form, border, sets)] += weight
                observed_total = sum(observed.values())
                predicted_total = sum(predicted.values())
                self.assertEqual(dict(predicted),
                                 {key: Fraction(count * predicted_total, observed_total)
                                  for key, count in observed.items()})

    def test_iid_reverse_row_on_augmented_state(self):
        for p, i, c, r in ((2, 1, 1, 1), (2, 2, 2, 0), (3, 1, 3, 1),
                            (3, 0, 3, 1), (3, 2, 2, 2)):
            with self.subTest(p=p, i=i, c=c, r=r):
                form = alt(p, i + c, i + r)
                quotient_form = [row[i:] for row in form[i:]]
                counts = Counter()
                for row in product(range(p), repeat=i + c):
                    basis = list(nullspace(p, [row], i + c))
                    projected = rref(p, [v[i:] for v in basis], c)[0]
                    remaining_c = len(projected)
                    remaining_i = len(basis) - remaining_c
                    remaining_r = remaining_c - alt_subspace_rank(p, projected, quotient_form)
                    counts[remaining_i, remaining_c, remaining_r] += 1
                self.assertEqual(iid_reverse_row(p, (i, c, r)),
                                 {key: Fraction(value, p**(i + c)) for key, value in counts.items()})

    def test_exact_and_iid_shared_line_overlap_and_plateau(self):
        sets = ((), (0,), (1,), (0, 1))
        for p in (2, 3):
            form = alt(p, 2, 2)
            exact_total = iid_total = plateau_exact = plateau_iid = 0
            overlap_exact = overlap_iid = 0
            for border in columns(p, 4, 2):
                weight = border_completion(p, 2, 2, form, border)
                dims = tuple(c for c, _ in projected_flag(p, 1, form, border, sets)[0])
                exact_total += weight
                iid_total += 1
                if dims[1] == 1:
                    plateau_exact += weight
                    plateau_iid += 1
                if dims[:3] == (0, 1, 1):
                    overlap_exact += weight
                    overlap_iid += 1
            single_sites_nonzero = Fraction(p*p - 1, p*p)
            self.assertEqual(Fraction(plateau_iid, iid_total),
                             Fraction(1, p**4) + single_sites_nonzero / p)
            self.assertEqual(Fraction(overlap_iid, iid_total),
                             (single_sites_nonzero / p)**2 * (1 - Fraction(1, p)))
            if p == 2:
                self.assertEqual(Fraction(plateau_exact, exact_total), Fraction(2, 5))
                self.assertEqual(Fraction(overlap_exact, exact_total), Fraction(1, 5))

    def test_border_total_variation_bound(self):
        for p, e, d, t, r in ((2, 5, 1, 3, 1), (2, 10, 1, 4, 2),
                             (3, 6, 1, 2, 0), (3, 5, 1, 2, 2)):
            with self.subTest(p=p, e=e, d=d, t=t, r=r):
                form = alt(p, t, r)
                weights = [border_completion(p, e, d, form, border)
                           for border in columns(p, 2 * d, t)]
                total = sum(weights)
                self.assertEqual(total, embedding_count(p, e, t, r))
                distance = sum(abs(Fraction(weight, total) - Fraction(1, len(weights)))
                               for weight in weights) / 2
                self.assertLessEqual(distance, Fraction(p)**(2*t - 2*(e-d)) / (p*p - 1))


    def test_fixed_one_logical_prefix_skip_parity_products(self):
        for p in (2, 3, 5):
            x = Fraction(1, p)
            rate = (1-x) * (1-x*x)
            cutoff, order = 20, 64
            q = [Fraction(1)]
            for j in range(1, order + 1):
                q.append(q[-1] * (1-x**j))
            q_hi = q[-1]
            q_lo = q_hi * (1 - x**(order + 1)/(1-x))
            d_hi = prod(1-x**(2*j) for j in range(1, order + 1))
            d_lo = d_hi * (1 - x**(2*(order + 1))/(1-x*x))
            # Q_inf > 1/4 for all p >= 2 (first 3 factors and remaining tail).
            self.assertGreater(q[3] * (1 - x**4/(1-x)), Fraction(1, 4))
            omitted = 32*x**(2*(cutoff + 1))/(1-x*x)**2
            for parity in (0, 1):
                mass_without_qinf = rate * sum(
                    x**(i*j + 2*i + 2*j)/(q[i]*q[j])
                    for i, j in product(range(cutoff + 1), repeat=2)
                    if (i+j) % 2 == parity
                )
                summation_lo = q_lo * mass_without_qinf
                summation_hi = q_hi * mass_without_qinf + omitted
                product_bounds = [
                    ((1-x)**2 + (-1)**parity * (1+x)**2 * q_end**4/d_end**2)
                    / (2*(1-x**3))
                    for q_end, d_end in ((q_lo, d_hi), (q_hi, d_lo))
                ]
                self.assertLessEqual(summation_lo, max(product_bounds))
                self.assertLessEqual(min(product_bounds), summation_hi)
                self.assertLess(summation_hi - summation_lo, Fraction(1, 10**9))


    def test_erasure_dimension_alone_is_not_markov(self):
        transitions = Counter()
        for stabilizers in subspaces(2, 8, 3):
            if any(pairing(2, a, b) for a, b in combinations(stabilizers, 2)):
                continue
            dimensions = []
            for e in (1, 2, 3):
                projection = rank(2, [row[:2*e] for row in stabilizers], 2*e)
                opposite = rank(2, [row[2*e:] for row in stabilizers], 8-2*e)
                dimensions.append(2*e - projection - (3-opposite))
            transitions[tuple(dimensions)] += 1
        self.assertEqual(sum(transitions.values()), 11475)
        for c3, expected in ((1, Fraction(2, 7)), (2, Fraction(10, 41))):
            total = sum(count for (_, mid, late), count in transitions.items()
                        if mid == 1 and late == c3)
            self.assertEqual(Fraction(transitions[1, 1, c3], total), expected)


if __name__ == "__main__":
    unittest.main(verbosity=2)
