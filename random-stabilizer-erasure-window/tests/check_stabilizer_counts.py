# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Compare factorized stabilizer counts with direct finite-field enumeration."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import prod
import unittest


def isotropic_count(p, n, s):
    """Count s-dimensional isotropic spaces in a symplectic 2n-space."""
    if not 0 <= s <= n:
        return 0
    # At extension j, choose a vector in U^perp outside U, then divide
    # the number of ordered symplectic-isotropic frames by their GL(s) count.
    numerator = prod(p ** (2 * n - j) - p**j for j in range(s))
    denominator = prod(p**s - p**j for j in range(s))
    return numerator // denominator


def symplectic_group_order(p, n):
    return p ** (n * n) * prod(p ** (2 * j) - 1 for j in range(1, n + 1))


def projection_count(p, n, h, m):
    """Count a projected support with radical dimension h and rank 2m."""
    if h < 0 or m < 0 or h + m > n:
        return 0
    nondegenerate = symplectic_group_order(p, n - h) // (
        symplectic_group_order(p, m) * symplectic_group_order(p, n - h - m)
    )
    return isotropic_count(p, n, h) * nondegenerate


def formula_count(p, e, b, s):
    counts = Counter()
    for f, g in product(range(e + 1), range(b + 1)):
        t = s - f - g
        for m in range(t // 2 + 1):
            h = t - 2 * m
            e_count = projection_count(p, e - f, h, m)
            b_count = projection_count(p, b - g, h, m)
            if not e_count or not b_count:
                continue
            radical_order = prod(p**h - p**j for j in range(h))
            isometry_count = (
                p ** (2 * m * h) * radical_order * symplectic_group_order(p, m)
            )
            key = (f, g, h, e - f - h - m, b - g - h - m)
            counts[key] += (isotropic_count(p, e, f) * isotropic_count(p, b, g)
                            * e_count * b_count * isometry_count)
    return counts


def reduced_rows(p, matrix, width):
    rows = [list(row) for row in matrix]
    pivots = []
    for column in range(width):
        next_row = len(pivots)
        for i in range(next_row, len(rows)):
            if rows[i][column] % p:
                break
        else:
            continue
        rows[next_row], rows[i] = rows[i], rows[next_row]
        row = rows[next_row]
        inverse = pow(row[column] % p, -1, p)
        rows[next_row] = row = [(inverse * value) % p for value in row]
        for i, other in enumerate(rows):
            if i != next_row and other[column] % p:
                factor = other[column]
                rows[i] = [(a - factor * b) % p for a, b in zip(other, row)]
        pivots.append(column)
    return rows[:len(pivots)], pivots


def nullspace(p, matrix, width):
    rows, pivots = reduced_rows(p, matrix, width)
    for free_column in range(width):
        if free_column in pivots:
            continue
        vector = [0] * width
        vector[free_column] = 1
        for row, pivot in zip(rows, pivots):
            vector[pivot] = -row[free_column] % p
        yield vector


def commutator(p, first, second):
    return sum(first[i] * second[i + 1] - first[i + 1] * second[i]
               for i in range(0, len(first), 2)) % p


def rref_subspaces(p, width, dimension):
    """Enumerate the unique reduced row echelon basis of every subspace."""
    for pivots in combinations(range(width), dimension):
        free_entries = [(row, column) for row, pivot in enumerate(pivots)
                        for column in range(pivot + 1, width) if column not in pivots]
        rows = [[int(column == pivot) for column in range(width)] for pivot in pivots]
        for entries in product(range(p), repeat=len(free_entries)):
            for (row, column), value in zip(free_entries, entries):
                rows[row][column] = value
            yield rows


def local_logicals(p, rows, to_keep, to_omit):
    """Obtain rank and radical by directly forming supported commutant rows."""
    projection = [row[to_keep] for row in rows]
    opposite = [row[to_omit] for row in rows]
    opposite_width = to_omit.stop - to_omit.start
    local_dimension = len(rows) - len(reduced_rows(p, opposite, opposite_width)[1])
    equations = [
        tuple((-row[i + 1] if i % 2 == 0 else row[i - 1]) % p
              for i in range(len(row)))
        for row in projection
    ]
    support = list(nullspace(p, equations, to_keep.stop - to_keep.start))
    gram = [[commutator(p, a, b) for b in support] for a in support]
    pairing_rank = len(reduced_rows(p, gram, len(support))[1])
    if pairing_rank % 2:
        raise ArithmeticError("Alternating form has odd rank")
    return local_dimension, len(support) - local_dimension - pairing_rank, pairing_rank // 2


def brute_count(p, e, b, s):
    counts = Counter()
    left = slice(0, 2 * e)
    right = slice(2 * e, 2 * (e + b))
    for rows in rref_subspaces(p, 2 * (e + b), s):
        if any(commutator(p, first, second) for first, second in combinations(rows, 2)):
            continue
        f, h, exp_a = local_logicals(p, rows, left, right)
        g, other_h, exp_b = local_logicals(p, rows, right, left)
        if h != other_h or h + exp_a + exp_b != e + b - s:
            raise ArithmeticError("Incompatible local logical dimensions")
        counts[f, g, h, exp_a, exp_b] += 1
    return counts


def algebra_marginal(counts):
    marginal = Counter()
    for (_, _, h, a, b), multiplicity in counts.items():
        marginal[h, a, b] += multiplicity
    return marginal


def c_product(p, size):
    return prod((Fraction(1) - Fraction(1, p**j) for j in range(1, size + 1)),
                start=Fraction(1))


def gaussian_binomial(p, n, r):
    if not 0 <= r <= n:
        return 0
    return (prod(p**n - p**j for j in range(r))
            // prod(p**r - p**j for j in range(r)))


def matrix_codimension_probability(p, rows, delta, c):
    columns = rows + delta
    rank = rows - c
    if not 0 <= rank <= min(rows, columns):
        return Fraction(0)
    count = gaussian_binomial(p, rows, rank) * prod(
        p**columns - p**j for j in range(rank)
    )
    return Fraction(count, p ** (rows * columns))


def alternating_nullity_probability(p, c, h):
    if not 0 <= h <= c or (c - h) % 2:
        return Fraction(0)
    r = c - h
    basis_count = prod(p**r - p**j for j in range(r))
    form_count = basis_count // symplectic_group_order(p, r // 2)
    return Fraction(gaussian_binomial(p, c, h) * form_count, p ** (c * (c - 1) // 2))


def critical_joint_at_cutoff(p, delta, c, h, cutoff):
    """Approximate infinite-product joint probability by a rational cutoff."""
    if c < max(0, -delta):
        return Fraction(0)
    rank_factor = Fraction(1, p ** (c * (c + delta)))
    rank_factor *= c_product(p, cutoff) / (c_product(p, c) * c_product(p, c + delta))
    return rank_factor * alternating_nullity_probability(p, c, h)


class StabilizerCountChecks(unittest.TestCase):
    def test_counts_by_local_intersections_and_recoverable_dimensions(self):
        cases = ((2, 1, 1), (2, 1, 2), (3, 1, 1), (5, 1, 1), (2, 2, 2))
        for p, e, b in cases:
            ranks = range(e + b + 1) if e + b < 4 else (2,)
            for s in ranks:
                with self.subTest(p=p, e=e, b=b, s=s):
                    brute = brute_count(p, e, b, s)
                    self.assertEqual(formula_count(p, e, b, s), brute)
                    self.assertEqual(sum(brute.values()), isotropic_count(p, e + b, s))

    def test_all_algebra_outcomes_for_three_qubits(self):
        counts = algebra_marginal(brute_count(2, 1, 2, 2))
        self.assertEqual(sum(counts.values()), 315)
        self.assertEqual(counts, {(0, 0, 1): 165, (0, 1, 0): 15, (1, 0, 0): 135})

    def test_same_fidelity_distinct_recoverable_algebra(self):
        counts = algebra_marginal(brute_count(2, 2, 2, 2))
        self.assertEqual(counts, {
            (0, 0, 2): 15, (0, 1, 1): 2625, (0, 2, 0): 15,
            (1, 0, 1): 675, (1, 1, 0): 675, (2, 0, 0): 1350,
        })
        fidelity_quarter = {key: value for key, value in counts.items()
                            if key[0] + 2 * key[1] == 2}
        self.assertEqual(sum(fidelity_quarter.values()), 3975)
        self.assertEqual(Fraction(fidelity_quarter[0, 1, 1], 3975), Fraction(35, 53))
        self.assertEqual(Fraction(fidelity_quarter[2, 0, 0], 3975), Fraction(18, 53))

    def test_critical_factors_against_independent_matrix_enumeration(self):
        for p, rows, columns in ((2, 3, 3), (2, 3, 4), (3, 2, 2), (3, 2, 1)):
            codimensions = Counter()
            for entries in product(range(p), repeat=rows * columns):
                matrix = [entries[i * columns:(i + 1) * columns] for i in range(rows)]
                codimensions[rows - len(reduced_rows(p, matrix, columns)[1])] += 1
            for c in range(rows + 1):
                self.assertEqual(
                    Fraction(codimensions[c], p ** (rows * columns)),
                    matrix_codimension_probability(p, rows, columns - rows, c),
                )

        for p, c in ((2, 4), (2, 5), (3, 4)):
            nullities = Counter()
            pairs = tuple(combinations(range(c), 2))
            for entries in product(range(p), repeat=len(pairs)):
                matrix = [[0] * c for _ in range(c)]
                for (i, j), value in zip(pairs, entries):
                    matrix[i][j], matrix[j][i] = value, -value % p
                nullities[c - len(reduced_rows(p, matrix, c)[1])] += 1
            for h in range(c + 1):
                self.assertEqual(Fraction(nullities[h], p**len(pairs)),
                                 alternating_nullity_probability(p, c, h))

    def test_symplectic_embedding_count_by_prescribed_form(self):
        for p, b, s in ((2, 2, 3), (2, 2, 2), (3, 1, 2)):
            counts = Counter()
            for entries in product(range(p), repeat=2 * b * s):
                columns = [entries[2 * b * i:2 * b * (i + 1)] for i in range(s)]
                if len(reduced_rows(p, columns, 2 * b)[1]) != s:
                    continue
                gram = tuple(commutator(p, first, second)
                             for first, second in combinations(columns, 2))
                counts[gram] += 1
            pairs = tuple(combinations(range(s), 2))
            for gram in product(range(p), repeat=len(pairs)):
                matrix = [[0] * s for _ in range(s)]
                for (i, j), value in zip(pairs, gram):
                    matrix[i][j], matrix[j][i] = value, -value % p
                m = len(reduced_rows(p, matrix, s)[1]) // 2
                nullity = s - 2 * m
                if m + nullity > b:
                    self.assertEqual(counts[gram], 0)
                    continue
                expected = (symplectic_group_order(p, b)
                            // symplectic_group_order(p, b - m))
                expected *= prod(p ** (2 * (b - m) - j) - p**j
                                 for j in range(nullity))
                self.assertEqual(counts[gram], expected)
                exponent = 2 * b * s - s * (s - 1) // 2
                correction = prod(
                    (1 - Fraction(1, p ** (2 * j))
                     for j in range(b - m - nullity + 1, b + 1)),
                    start=Fraction(1),
                )
                self.assertEqual(expected, p**exponent * correction)

    def test_critical_limit_against_finite_stabilizer_counts(self):
        # These are exact finite distributions. Compare a central rectangle
        # against the limiting formula with an explicit product-tail budget.
        for p, delta, e, b in ((2, 0, 16, 40), (2, -1, 16, 40), (3, 1, 14, 38)):
            with self.subTest(p=p, delta=delta):
                s = 2 * e + delta
                total = isotropic_count(p, e + b, s)
                counts = Counter()
                for (f, g, h, _, _), multiplicity in formula_count(p, e, b, s).items():
                    counts[g - f - delta, h] += multiplicity
                cutoff = 48
                product_tail = Fraction(1, (p - 1) * p**cutoff)
                for c in range(max(0, -delta), 6):
                    for h in range(c + 1):
                        finite = Fraction(counts[c, h], total)
                        limiting = critical_joint_at_cutoff(p, delta, c, h, cutoff)
                        self.assertLess(abs(finite - limiting) + product_tail,
                                        Fraction(1, 10**5))

    def test_total_variation_certificate(self):
        for p, delta, e, b in ((2, 0, 12, 26), (2, -2, 14, 32), (3, 1, 10, 26)):
            s = 2 * e + delta
            total = isotropic_count(p, e + b, s)
            counts = Counter()
            for (i, j, r, _, _), count in formula_count(p, e, b, s).items():
                counts[j - i - delta, r] += count
            cutoff = 72
            product_tail = Fraction(1, (p - 1) * p**cutoff)
            common_mass = sum(
                min(Fraction(count, total),
                    (1 - product_tail) * critical_joint_at_cutoff(p, delta, c, r, cutoff))
                for (c, r), count in counts.items()
            )
            q = Fraction(p)
            bound = (q**(-2 * (b - e - delta)) / (p*p - 1)
                     * (1 + (p+1)*q**(-delta) + q**(-2*delta))
                     + (1 + 2*q**(-delta)) / (p-1) * q**(-2*e))
            self.assertLess(1 - common_mass, bound)

    def test_large_dimensions_sum_and_exchange_symmetry(self):
        for p, e, b, s in ((2, 5, 4, 4), (3, 5, 7, 9), (5, 7, 2, 6)):
            with self.subTest(p=p, e=e, b=b, s=s):
                counts = formula_count(p, e, b, s)
                self.assertEqual(sum(counts.values()), isotropic_count(p, e + b, s))
                self.assertEqual(formula_count(p, b, e, s),
                                 {(g, f, h, a_b, a_e): count
                                  for (f, g, h, a_e, a_b), count in counts.items()})


if __name__ == "__main__":
    unittest.main(verbosity=2)
