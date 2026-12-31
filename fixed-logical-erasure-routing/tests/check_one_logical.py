# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check fixed-logical routing and local-intersection moments with rational bounds."""

from fractions import Fraction
from itertools import product
from math import prod
import unittest


def q_product(q, count, step=1):
    return prod((1 - q**(step * j) for j in range(1, count + 1)),
                start=Fraction(1))


def fixed_logical_weight(q, k, i, j, a, b, r, product_cutoff):
    """Upper estimate of the limiting mass, truncating its infinite product."""
    degree = i*j + r*(i+j) + 2*i*b + 2*j*a + r*(r-1)//2
    numerator = q**degree * q_product(q, k, 2) * q_product(q, product_cutoff)
    denominator = (
        q_product(q, i) * q_product(q, j) * q_product(q, r)
        * q_product(q, a, 2) * q_product(q, b, 2)
    )
    return numerator / denominator


def fixed_logical_masses(q, k, imbalance, index_cutoff, product_cutoff):
    for a, b in product(range(k+1), repeat=2):
        r = k - a - b
        if r < 0:
            continue
        offset = imbalance + a - b
        for i in range(max(0, -offset), index_cutoff + 1):
            j = i + offset
            yield i, j, a, b, r, fixed_logical_weight(
                q, k, i, j, a, b, r, product_cutoff
            )


def theta_mean(q, offset, count):
    return sum(((-1)**j * q**(j*offset + j*(j+1)//2) for j in range(count)),
               start=Fraction(0))


def mass_truncation_error(q, k, imbalance, index_cutoff, product_cutoff, mass):
    """Absolute error after cutoff, even with a factor at most p**(i+j)."""
    # Five denominator products each exceed 1/4 for 0 < q <= 1/2.
    # If j=i+m then |m| <= |L|+k and the degree is at least i*j.
    start = index_cutoff + 1
    shift = abs(imbalance) + k
    omitted_degree = start*start - (shift+2)*start + shift
    profiles = (k+1)*(k+2)//2
    omitted = 4**5 * profiles * q**omitted_degree / (1-q)
    product_error = mass * q**(product_cutoff+1) / (1-q)
    return omitted + product_error


class OneLogicalChecks(unittest.TestCase):
    def test_closed_law_on_both_sides(self):
        for p, imbalance in ((2, -3), (2, 0), (2, 3), (3, 1), (5, -1)):
            with self.subTest(p=p, imbalance=imbalance):
                q = Fraction(1, p)
                already = {}
                for _, _, a, b, r, mass in fixed_logical_masses(q, 1, imbalance, 20, 45):
                    already[a,b,r] = already.get((a,b,r), 0) + mass
                f = theta_mean(q, imbalance, 30)
                g = theta_mean(q, -imbalance, 30)
                s = (1-g-q*f)/(1-q)
                loss = (1-f-q*g)/(1-q)
                classical = (1+q)*(f+g-1)/(1-q)
                theta_tail = q**(30*31//2 - 30*abs(imbalance)) / (1-q)
                self.assertLess(abs(f*q**imbalance-g)
                                + (1+q**imbalance)*theta_tail, Fraction(1, 10**12))
                for profile, closed in (
                    ((0,1,0), s), ((1,0,0), loss), ((0,0,1), classical)
                ):
                    estimate = already[profile]
                    truncation = mass_truncation_error(q, 1, imbalance, 20, 45, estimate)
                    self.assertLess(abs(estimate-closed) + truncation + 6*theta_tail,
                                    Fraction(1, 10**12))
                self.assertEqual(s+loss+classical, 1)
                self.assertEqual(s+q*classical+q*q*loss, 1-(1-q*q)*g)

    def test_gaussian_series_for_higher_moments(self):
        for p, offset, h in ((2, -3, 2), (2, 0, 6), (2, 5, 4), (3, -1, 3)):
            with self.subTest(p=p, offset=offset, h=h):
                q = Fraction(1, p)
                cutoff = 25
                prod_cap = 48
                direct = sum(
                    q_product(q, prod_cap) * q**(i*(i+offset)+h*i)
                    / (q_product(q, i)*q_product(q, i+offset))
                    for i in range(max(0, -offset), cutoff)
                )
                direct_tail = (direct*q**(prod_cap+1)/(1-q)
                               + 16*q**(cutoff*(cutoff+offset+h))/(1-q))
                series = sum(
                    (-1)**n * q**(n*offset+n*(n+1)//2)
                    * prod((1-q**(h-1+j))/(1-q**j) for j in range(1, n+1))
                    for n in range(cutoff)
                )
                series_tail = 4*q**(cutoff*offset+cutoff*(cutoff+1)//2)/(1-q)
                self.assertLess(abs(direct-series)+direct_tail+series_tail,
                                Fraction(1, 10**12))

    def test_mixed_size_moments(self):
        for p, k, imbalance in ((2, 0, 0), (2, 1, -2), (2, 2, 1), (3, 3, 1)):
            with self.subTest(p=p, k=k, imbalance=imbalance):
                q = Fraction(1, p)
                total = 0
                erased, survivor, both = 0, 0, 0
                for i, j, _, _, _, mass in fixed_logical_masses(q, k, imbalance, 20, 45):
                    total += mass
                    left, right = p**i - 1, p**j - 1
                    erased += left * mass
                    survivor += right * mass
                    both += left * right * mass
                epsilon = Fraction(1, 10**12)
                expected = (1, q**(k+imbalance), q**(k-imbalance), q**(2*k-1))
                for estimate, truth in zip((total, erased, survivor, both), expected):
                    truncation = mass_truncation_error(q, k, imbalance, 20, 45, estimate)
                    self.assertLess(abs(estimate-truth) + truncation, epsilon)

    def test_finite_tilt_first_order_moment(self):
        for p, k, imbalance in ((2, 1, 0), (2, 2, -1), (3, 2, 1)):
            with self.subTest(p=p, k=k, imbalance=imbalance):
                q = Fraction(1, p)
                scale = p**(3*k + abs(imbalance))
                estimate = sum(
                    Fraction(p**(2*(i+a+r)), scale) * mass
                    for i, _, a, _, r, mass in fixed_logical_masses(q, k, imbalance, 20, 60)
                )
                truth = 1 + q**(2*imbalance) + (p+1)*q**(imbalance-k)
                tail = mass_truncation_error(q, k, imbalance, 20, 60, estimate)
                self.assertLess(abs(scale*estimate-truth) + scale*tail,
                                Fraction(1, 10**10))
