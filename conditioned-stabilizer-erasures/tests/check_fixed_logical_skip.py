# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact interval tests for the fixed-one-logical first-failure probability."""

from fractions import Fraction
from itertools import product
from math import prod
import unittest


def product_bounds(x, cutoff, stride=1):
    upper = prod((1 - x**(stride*j) for j in range(1, cutoff+1)),
                 start=Fraction(1))
    tail = x**(stride*(cutoff+1)) / (1-x**stride)
    return upper*(1-tail), upper


def closed_interval(x, parity, cutoff):
    q_lo, q_hi = product_bounds(x, cutoff)
    d_lo, d_hi = product_bounds(x, cutoff, 2)
    even_part = (1-x)**2
    odd_lo = (1+x)**2 * q_lo**4 / d_hi**2
    odd_hi = (1+x)**2 * q_hi**4 / d_lo**2
    normalizer = 2*(1-x**3)
    if parity == 0:
        return (even_part+odd_lo)/normalizer, (even_part+odd_hi)/normalizer
    return (even_part-odd_hi)/normalizer, (even_part-odd_lo)/normalizer


def sum_interval(x, parity, index_cutoff, product_cutoff):
    q_lo, q_hi = product_bounds(x, product_cutoff)
    partial = [Fraction(1)]
    for i in range(1, index_cutoff):
        partial.append(partial[-1]*(1-x**i))
    total = sum(
        x**(i*j+2*(i+j))/(partial[i]*partial[j])
        for i,j in product(range(index_cutoff), repeat=2)
        if (j-i) % 2 == parity
    )
    # For x <= 1/2 all Q_i exceed 1/4. Drop x^(ij) in the omitted terms.
    tail = 32*x**(2*index_cutoff)/(1-x**2)**2
    weight = (1-x)*(1-x**2)
    return weight*q_lo*total, weight*q_hi*(total+tail)


class FixedLogicalSkipChecks(unittest.TestCase):
    def test_parity_product_against_rational_double_sum(self):
        for p, parity in product((2,3,5), (0,1)):
            with self.subTest(p=p, parity=parity):
                x = Fraction(1,p)
                lo_sum, hi_sum = sum_interval(x, parity, 28, 56)
                lo_prod, hi_prod = closed_interval(x, parity, 56)
                self.assertLessEqual(lo_sum, hi_prod)
                self.assertLessEqual(lo_prod, hi_sum)
                self.assertLess(max(hi_sum, hi_prod)-min(lo_sum, lo_prod),
                                Fraction(1,10**12))

    def test_binary_examples(self):
        for parity, lower in ((0,16171995198), (1,12399433373)):
            lo, hi = closed_interval(Fraction(1,2), parity, 56)
            self.assertGreater(lo, Fraction(lower,10**11))
            self.assertLess(hi, Fraction(lower+1,10**11))


if __name__ == "__main__":
    unittest.main(verbosity=2)
