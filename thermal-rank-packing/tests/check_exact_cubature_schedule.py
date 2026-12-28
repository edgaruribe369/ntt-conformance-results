"""Integer-verified finite spin schedule for binary product registers."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from bisect import bisect_left
from fractions import Fraction
from functools import lru_cache
from math import comb, isqrt
import unittest


@lru_cache
def binomial_spectrum(ground, excited, copies):
    """Store the exact integer masses and ranks at excitation-shell boundaries."""
    assert ground >= excited > 0 and copies >= 0
    ranks, prefixes, levels = [], [], []
    rank = mass = 0
    for excitations in range(copies + 1):
        size = comb(copies, excitations)
        eigenvalue = ground**(copies - excitations) * excited**excitations
        rank += size
        mass += size * eigenvalue
        ranks.append(rank)
        prefixes.append(mass)
        levels.append(eigenvalue)
    assert rank == 2**copies and mass == (ground + excited)**copies
    return ranks, prefixes, levels


def prefix(spectrum, r):
    ranks, prefixes, levels = spectrum
    assert 0 <= r <= ranks[-1]
    if not r:
        return 0
    index = bisect_left(ranks, r)
    start = ranks[index-1] if index else 0
    mass = prefixes[index-1] if index else 0
    return mass + (r-start)*levels[index]


def optimized_error(spectrum, k, fallback, filler):
    """Minimize the exact arithmetic upper certificate over all feasible ranks."""
    ranks, masses, _ = spectrum
    dimension, denominator = ranks[-1], masses[-1]
    cost = fallback.numerator
    penalty = filler * fallback.denominator - cost
    assert 0 <= cost and 0 <= penalty
    lower, upper = 0, dimension//k
    while lower < upper:
        r = (lower + upper)//2
        added_good = prefix(spectrum, r+1) - prefix(spectrum, r)
        end = dimension - (k-1)*r
        added_filler = prefix(spectrum, end) - prefix(spectrum, end-k+1)
        if penalty*added_filler < cost*added_good:
            lower = r+1
        else:
            upper = r
    r = lower
    bottom = denominator - prefix(spectrum, dimension - (k-1)*r)
    middle = denominator - prefix(spectrum, r) - bottom
    return (fallback*middle + filler*bottom)/denominator


@lru_cache(maxsize=None)
def dyadic_fallback(N):
    """Upper bound on relative excess from an explicitly binned Fourier PVM."""
    D = N+1
    scale = 1 << 40
    trace = 0
    start = 0
    while start < D:
        lower_half = 2*start <= N
        distance = 1 + min(start, N-start)
        shell = 1 << (distance.bit_length() - 1)
        stop = start+1
        while stop < D and (2*stop <= N) == lower_half:
            distance = 1 + min(stop, N-stop)
            if not shell <= distance < 2*shell:
                break
            stop += 1
        width_cap = 1
        while width_cap**3 < shell**2:
            width_cap += 1
        for lo in range(start, stop, width_cap):
            hi = min(lo+width_cap, stop)
            width = hi-lo
            z = (hi+lo-1-N)*(scale//2)
            # Round each nonnegative contribution down, retaining a lower FI.
            transverse = sum(isqrt((N-r)*(r+1)*scale**2)
                             for r in range(lo,hi-1))//width
            trace += width*(z*z + transverse*transverse)
        start = stop
    excess = Fraction(N*N*D*scale**2-4*trace, 2*N*D*scale**2)
    assert 0 <= excess <= Fraction(N, 2)
    return excess


@lru_cache(maxsize=None)
def spin_distribution(n):
    """Deficit-weighted exact tracial spin law, with all spins included."""
    assert n >= 1
    result = []
    dimension = 2**n
    mass = previous = casimir = 0
    for term in range(n//2 + 1):
        N = n-2*term
        count = comb(n, term)
        weight = (count-previous)*(N+1)
        previous = count
        mass += weight
        casimir += N*(N+2)*weight
        if N:
            result.append((N,N*weight))
    assert mass == dimension and casimir == 3*n*dimension
    return result, sum(weight for _,weight in result)


def all_spin_error(n, ground, excited, m, with_middle=True):
    result, weight_sum = spin_distribution(n)
    spectrum = binomial_spectrum(ground, excited, m)
    ranks, prefixes, _ = spectrum
    dimension, denominator = ranks[-1], prefixes[-1]
    total = Fraction()
    for N, weight in result:
        k = (N+2)//2
        fallback = dyadic_fallback(N)
        if k == 1:
            cost = Fraction()
        elif with_middle:
            cost = optimized_error(spectrum, k, fallback, 2*N)
        else:
            omitted = denominator-prefix(spectrum, dimension//k)
            cost = min(fallback, Fraction(2*N*omitted, denominator))
        total += weight*cost
    return total/weight_sum


def minimum_m(n, ground, excited, target, with_middle=True):
    assert ground > excited > 0 and target > 0
    low, high = 0, 32
    while all_spin_error(n, ground, excited, high, with_middle) > target:
        high *= 2
    while low < high:
        m = (low+high)//2
        if all_spin_error(n, ground, excited, m, with_middle) <= target:
            high = m
        else:
            low = m+1
    return low, all_spin_error(n, ground, excited, low, with_middle)


class Checks(unittest.TestCase):
    def test_ranks(self):
        for m in range(8):
            spectrum = binomial_spectrum(4, 1, m)
            masses = [4**(m-e) for e in range(m+1) for _ in range(comb(m,e))]
            for r in range(2**m + 1):
                self.assertEqual(prefix(spectrum, r), sum(masses[:r]))

    def test_brute_force_optimizer(self):
        for m in range(1,8):
            spectrum = binomial_spectrum(4, 1, m)
            ranks, prefixes, _ = spectrum
            for k in range(2, 12):
                for fallback in (Fraction(1, 3), Fraction(5, 3), Fraction(3)):
                    penalty = 7
                    errors = []
                    for r in range(ranks[-1]//k + 1):
                        bottom = prefixes[-1] - prefix(spectrum,ranks[-1]-(k-1)*r)
                        middle = prefixes[-1] - prefix(spectrum,r) - bottom
                        errors.append((fallback*middle+penalty*bottom)/prefixes[-1])
                    self.assertEqual(optimized_error(spectrum,k,fallback,penalty),min(errors))

    def test_reported_example(self):
        self.assertEqual(minimum_m(1024,4,1,Fraction(1,100))[0],58)
        self.assertEqual(minimum_m(1024,4,1,Fraction(1,100),False)[0],75)


def print_examples():
    for n, ground, excited, target in (
        (1024,4,1,Fraction(1,100)),
        (1024,4,1,Fraction(1,1000)),
        (4096,4,1,Fraction(1,100)),
        (1024,13,7,Fraction(1,100)),
    ):
        m, error = minimum_m(n, ground, excited, target)
        previous = all_spin_error(n, ground, excited, m-1)
        base_m, base_error = minimum_m(n, ground, excited, target, False)
        print(f"n={n}, p={Fraction(excited,ground+excited)}, target={float(target):.3%}: "
              f"rank split m={m} ({float(error):.10g}, previous {float(previous):.10g}), "
              f"prefix-only m={base_m} ({float(base_error):.10g})", flush=True)


if __name__ == "__main__":
    print_examples()
