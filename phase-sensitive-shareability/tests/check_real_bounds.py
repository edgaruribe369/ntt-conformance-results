# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check the real envelope against the full-Hilbert extension test."""
from math import sqrt

import numpy as np
from scipy.optimize import brentq

from check_extension_cones import full_extension_blocks, maximally_correlated, threshold


def group_value(d, hi, lo, count, cost):
    weight = np.clip((1/lo - cost) / (1/lo - 1/hi), 0.0, 1.0)
    return (sqrt(count*weight) + sqrt((d-count)*(1-weight)))**2 / d


def envelope(d, k, cost):
    size = k + d - 1
    low, large_count = divmod(size, d)
    concentrated_cut = size / (k*k + d-1)
    balanced_cut = size / ((d-large_count)*low**2 + large_count*(low+1)**2)
    uniform_cut = ((d-large_count)/low + large_count/(low+1)) / d
    if cost <= concentrated_cut:
        return group_value(d, k, 1, 1, cost)
    if cost <= balanced_cut:
        return size*cost/d
    if cost < uniform_cut:
        return group_value(d, low+1, low, large_count, cost)
    return 1.0


def margin(d, k, strength, coherence):
    matched = (1 + (d-1)*strength) / d**2
    mismatch = (1-strength) / d**2
    cost = (matched+(d-1)*mismatch) / (k*matched)
    fidelity = (matched+(d-1)*strength*coherence)/(d*matched)
    return envelope(d, k, cost) - fidelity


def check():
    total = 0
    for d, k in ((2, 2), (2, 4), (3, 2), (3, 3), (3, 4), (4, 2), (4, 3)):
        blocks = list(full_extension_blocks(d, k))
        for fraction in (1/4, 3/5, 1):
            coherence = fraction / d
            expected = brentq(lambda p: margin(d, k, p, coherence), 0, 1)
            source = np.full((d, d), coherence)
            np.fill_diagonal(source, 1/d)
            lower, upper, _ = threshold(maximally_correlated(source), k, blocks, k)
            assert lower-2e-8 <= expected <= upper+2e-8, (d, k, expected, lower, upper)
            if fraction == 1:
                assert abs(expected - (d+k)/(k*(d+1))) < 1e-12
            total += 1
    print(f"Verified {total} real thresholds against the full extension operator")


if __name__ == "__main__":
    check()
