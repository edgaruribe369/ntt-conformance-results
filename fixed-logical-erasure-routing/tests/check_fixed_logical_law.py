# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact checks of the fixed logical-register erasure law."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import prod
import unittest


def finite_product(p, length, step=1):
    return prod(1 - Fraction(1, p**(step * j)) for j in range(1, length + 1))


def gl_order(p, size):
    return prod(p**size - p**j for j in range(size))


def sp_order(p, half_dimension):
    return prod((p**(2*j) - 1) * p**(2*j - 1)
                for j in range(1, half_dimension + 1))


def isotropic_count(p, half_dimension, dimension):
    if not 0 <= dimension <= half_dimension:
        return 0
    return prod(p**(2*half_dimension - j) - p**j for j in range(dimension)) // gl_order(p, dimension)


def prescribed_projection_count(p, half_dimension, radical, half_rank):
    if half_rank + radical > half_dimension:
        return 0
    remaining = half_dimension - radical
    return (isotropic_count(p, half_dimension, radical) * sp_order(p, remaining)
            // (sp_order(p, half_rank) * sp_order(p, remaining - half_rank)))


def finite_orbit_counts(p, e, f, k):
    """Count graphs of anti-isometries between the two projected spaces."""
    s = e + f - k
    counts = Counter()
    for i, j in product(range(e + 1), range(f + 1)):
        t = s - i - j
        for h in range(t // 2 + 1):
            r = t - 2*h
            a, b = e - i - h - r, f - j - h - r
            if min(a, b) < 0:
                continue
            spatial = prod((isotropic_count(p, e, i), isotropic_count(p, f, j),
                            prescribed_projection_count(p, e-i, r, h),
                            prescribed_projection_count(p, f-j, r, h)))
            graph = gl_order(p, r) * p**(2*h*r) * sp_order(p, h)
            counts[i, j, a, b, r] = spatial * graph
    return counts


def limiting_weight(p, k, i, j, a, b, r):
    """Limiting mass divided by the common infinite product Q_inf."""
    d = i*j + r*(i+j) + 2*i*b + 2*j*a + r*(r-1)//2
    denominator = prod((finite_product(p, i), finite_product(p, j), finite_product(p, r),
                        finite_product(p, a, 2), finite_product(p, b, 2)))
    return Fraction(finite_product(p, k, 2), p**d * denominator)


def binary_frame_counts(e, f, k):
    """Enumerate F_2 two-generator subspaces directly as bit vectors."""
    n = e + f
    if n - k != 2:
        raise ValueError("checker only enumerates two-generator subspaces")
    e_mask = (1 << (2*e)) - 1
    b_mask = ((1 << (2*n)) - 1) ^ e_mask
    pair_mask = sum(1 << j for j in range(0, 2*n, 2))

    def pairing(x, y):
        y_swapped = ((y & pair_mask) << 1) | ((y >> 1) & pair_mask)
        return (x & y_swapped).bit_count() % 2

    counts = Counter()
    seen = set()
    for x, y in combinations(range(1, 1 << (2*n)), 2):
        if pairing(x, y):
            continue
        subspace = frozenset((x, y, x ^ y))
        if subspace in seen:
            continue
        seen.add(subspace)
        i = (1 + sum(not bool(v & b_mask) for v in subspace)).bit_length() - 1
        j = (1 + sum(not bool(v & e_mask) for v in subspace)).bit_length() - 1
        t = 2-i-j
        h = pairing(x & e_mask, y & e_mask)
        r = t-2*h
        a, b = e-i-h-r, f-j-h-r
        counts[i, j, a, b, r] += 1
    return counts


def infinity_product_bounds(p, order):
    upper = finite_product(p, order)
    return upper * (1 - Fraction(1, (p - 1)*p**order)), upper


def theta_partial(p, offset, terms):
    q = Fraction(1, p)
    value = sum((-1)**j * q**(j*offset + j*(j+1)//2) for j in range(terms))
    next_term = (-1)**terms * q**(terms*offset + terms*(terms+1)//2)
    return min(value, value + next_term), max(value, value + next_term)


def critical_tv_bound(p, e, imbalance, k):
    q = Fraction(1, p)
    f = e + imbalance
    s = e + f - k
    return q**s / (p - 1) + q**(2 * max(e, f)) / (p*p - 1)


class FixedLogicalLawChecks(unittest.TestCase):
    def test_graph_counts_against_binary_generator_enumeration(self):
        for e, f, k in ((1, 2, 1), (2, 1, 1), (1, 3, 2), (2, 2, 2)):
            with self.subTest(e=e, f=f, k=k):
                self.assertEqual(finite_orbit_counts(2, e, f, k), binary_frame_counts(e, f, k))

    def test_exact_reweighting_across_prime_fields(self):
        for p, e, f, k in ((2, 2, 2, 1), (3, 4, 2, 3), (5, 3, 6, 2), (2, 6, 6, 0)):
            with self.subTest(p=p, e=e, f=f, k=k):
                n = e+f
                s = n-k
                counts = finite_orbit_counts(p, e, f, k)
                total = isotropic_count(p, n, s)
                self.assertEqual(sum(counts.values()), total)
                common = (finite_product(p, e, 2)*finite_product(p, f, 2)
                          * finite_product(p, s)/finite_product(p, n, 2))
                for (i, j, a, b, r), count in counts.items():
                    u = e-i-a-r
                    self.assertEqual(u, f-j-b-r)
                    expected = common*limiting_weight(p, k, i, j, a, b, r)/finite_product(p, u, 2)
                    self.assertEqual(expected, Fraction(count, total))

    def test_explicit_total_variation_bound(self):
        for p, e, f, k in ((2, 18, 18, 1), (3, 12, 15, 2), (2, 17, 13, 2)):
            with self.subTest(p=p, e=e, f=f, k=k):
                counts = finite_orbit_counts(p, e, f, k)
                total = isotropic_count(p, e+f, e+f-k)
                q_inf_lower, _ = infinity_product_bounds(p, 100)
                overlap_lower = sum(min(Fraction(count, total),
                                        q_inf_lower*limiting_weight(p, k, *profile))
                                    for profile, count in counts.items())
                self.assertLess(1-overlap_lower, critical_tv_bound(p, e, f-e, k))

    def test_joint_gaussian_moments(self):
        def gaussian(p, n, r):
            if not 0 <= r <= n:
                return 0
            return prod(p**n-p**j for j in range(r)) // gl_order(p, r)

        for p, e, f, k in ((2, 2, 3, 2), (3, 4, 3, 1), (5, 3, 4, 2)):
            s = e+f-k
            counts = finite_orbit_counts(p, e, f, k)
            total = isotropic_count(p, e+f, s)
            for a, b in product(range(3), repeat=2):
                actual = sum(v*gaussian(p, i, a)*gaussian(p, j, b)
                             for (i, j, _, _, _), v in counts.items())
                expected = Fraction(isotropic_count(p, e, a)*isotropic_count(p, f, b)
                                    * gaussian(p, s, a+b),
                                    isotropic_count(p, e+f, a+b))
                self.assertEqual(Fraction(actual, total), expected)

    def test_gaussian_partial_theta_against_rectangular_moments(self):
        for p, offset, degree in ((2, 0, 2), (2, -3, 4), (3, 3, 4), (5, 0, 6)):
            q = Fraction(1, p)
            cutoff = 24
            product_lo, product_hi = infinity_product_bounds(p, 100)
            sum_factor = sum(q**(i*(i+offset)+degree*i)
                             / (finite_product(p, i)*finite_product(p, i+offset))
                             for i in range(max(0, -offset), cutoff))
            # Q_inf≥1/4 for primes p≥2, so the omitted sum has this geometric bound.
            tail = 16*q**(cutoff*(cutoff+offset)+degree*cutoff) / (1-q**(2*cutoff+offset+degree+1))
            rectangular_lo, rectangular_hi = product_lo*sum_factor, product_hi*sum_factor+tail

            # Independent summation of the decreasing tail of the alternating series.
            def term(n):
                coefficient = (finite_product(p, n+degree-1)
                               / (finite_product(p, n)*finite_product(p, degree-1)))
                return (-1)**n*q**(n*offset+n*(n+1)//2)*coefficient

            series = sum(term(n) for n in range(cutoff))
            series_lo, series_hi = sorted((series, series+term(cutoff)))
            self.assertLessEqual(rectangular_lo, series_hi)
            self.assertLessEqual(series_lo, rectangular_hi)

    def test_probability_ratios_for_one_logical_qudit(self):
        for p, imbalance in product((2, 3, 5), range(-3, 4)):
            q = Fraction(1, p)
            for a, b, target_imbalance, factor in ((1, 0, imbalance+1, q**(imbalance+1)),
                                                    (0, 1, imbalance-1, q**(1-imbalance))):
                for i in range(7):
                    j = i + imbalance + a - b
                    if j < 0:
                        continue
                    self.assertEqual(j, i + target_imbalance)
                    expected = factor * limiting_weight(p, 1, i, j, 0, 0, 1)/(1+q)
                    self.assertEqual(expected, limiting_weight(p, 1, i, j, a, b, 0))

    def test_binary_balanced_and_one_site_imbalance_examples(self):
        p, q = 2, Fraction(1, 2)

        def classical_bounds(imbalance):
            return tuple((1+q)*((1+q**imbalance)*f-1)/(1-q)
                         for f in theta_partial(p, imbalance, 15))

        balanced = classical_bounds(0)
        one_site = classical_bounds(1)
        for lo, hi, lower, upper in ((balanced[0], balanced[1], 6619291082, 6619291083),
                                     (one_site[0], one_site[1], 5071063375, 5071063376)):
            self.assertGreater(lo, Fraction(lower, 10**10))
            self.assertLess(hi, Fraction(upper, 10**10))
        loss0 = tuple((1-h)/2 for h in reversed(balanced))
        self.assertGreater(loss0[0], Fraction(1690354458, 10**10))
        self.assertLess(loss0[1], Fraction(1690354459, 10**10))
        coherent1 = tuple(h/(1+q) for h in balanced)
        self.assertGreater(coherent1[0], Fraction(4412860721, 10**10))
        self.assertLess(coherent1[1], Fraction(4412860722, 10**10))

        # Compare a stationary partial-theta prediction with independent exact graph counts.
        e = 24
        counts = finite_orbit_counts(p, e, e+1, 1)
        norm = isotropic_count(p, 2*e+1, 2*e)
        observed = Fraction(sum(v for (_, _, _, b, _), v in counts.items() if b == 1), norm)
        error = critical_tv_bound(p, e, 1, 1)
        self.assertGreater(observed, coherent1[0]-error)
        self.assertLess(observed, coherent1[1]+error)


if __name__ == "__main__":
    unittest.main(verbosity=2)
