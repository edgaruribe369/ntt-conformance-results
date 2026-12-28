"""Compare like-for-like thermal register schedules in a numerically evaluated model."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from functools import lru_cache
from math import fsum
from pathlib import Path
import sys

import numpy as np

from verify_local_dilation import measurements

# Use the earlier exact spectral sampler and baseline Fourier construction.
path = Path(__file__).resolve()
old_tests = next(candidate for root in path.parents[1:3]
                 if (candidate := root / "thermal-rank-packing" / "tests").is_dir())
sys.path.insert(0, str(old_tests))
from check_exact_cubature_schedule import binomial_spectrum, dyadic_fallback, prefix, spin_distribution


def local_cost(N, epsilon):
    cert, _, _, _, _ = measurements(N, epsilon, lambda k: np.eye(1, k))
    k = len(cert)
    return k, cert[0] / (2*N), max(cert[1:]) / (2*N), np.mean(cert[1:]) / (2*N)


def optimum(spectrum, k, good, fallback, filler):
    """Top/bottom masses are exact; ranking costs are floating point."""
    dimension, denominator = spectrum[0][-1], spectrum[1][-1]
    lower, upper = 0, dimension//k
    while lower < upper:
        r = (lower + upper)//2
        pos = dimension - (k-1)*r
        add_good = prefix(spectrum, r+1) - prefix(spectrum, r)
        add_filler = prefix(spectrum, pos) - prefix(spectrum, pos-(k-1))
        if (filler-fallback)*(add_filler/denominator) < (fallback-good)*(add_good/denominator):
            lower = r+1
        else:
            upper = r
    r = lower
    g = prefix(spectrum, r)
    f = denominator - prefix(spectrum, dimension-(k-1)*r)
    t = denominator-g-f
    return good*(g/denominator) + filler*(f/denominator) + fallback*(t/denominator)


def schedule(n, ground, excited, target):
    spins, denominator = spin_distribution(n)
    roles = []
    omitted = 0.
    for N, raw_weight in spins:
        weight = raw_weight/denominator
        if weight < 1e-15:
            # Charge entire sector at the trivial n²-scale conditional gap.
            omitted += weight * N/2
            continue
        capacity, good, worst, mean = local_cost(N, target / 4)
        fallback = float(dyadic_fallback(N))
        roles.append((weight, capacity, min(good, fallback), fallback,
                      max(fallback, worst), max(fallback, mean), good+2*N))

    @lru_cache(maxsize=None)
    def evaluate(m, regime):
        spectrum = binomial_spectrum(ground, excited, m)
        return omitted + fsum(
            weight * optimum(spectrum, capacity, good, fallback,
                             (old, worst, mean)[regime])
            for weight, capacity, good, fallback, worst, mean, old in roles)

    def first_pass(regime):
        low, high = 0, 32
        while evaluate(high, regime) > target:
            high *= 2
        while low < high:
            trial = (low+high)//2
            if evaluate(trial, regime) <= target:
                high = trial
            else:
                low = trial+1
        return low, evaluate(low, regime), evaluate(low-1, regime)

    return [first_pass(regime) for regime in range(3)]


if __name__ == "__main__":
    for n, ground, excited, tolerance in ((1024, 4, 1, .01), (4096, 4, 1, .01),
                                            (1024, 13, 7, .01), (1024, 4, 1, .001)):
        print(f"{n=}, p={excited/(ground+excited):g}, {tolerance=}: {schedule(n, ground, excited, tolerance)}",
              flush=True)
