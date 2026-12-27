"""Reproduce the finite support and entropy results for alternating rotations."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from itertools import combinations
from math import log2, pi, sin, sqrt
from random import Random

import numpy as np
from scipy.optimize import linprog


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def high_pair_mass(probabilities):
    """Mass of high-score branches at each pair in the original ring order."""
    n = len(probabilities)
    return [sum(probabilities[(pair-j) % n] for j in range(1, n, 2))
            for pair in range(n)]


def consecutive_distribution(length, core, fraction):
    """The entropy minimizer, parameterized by its capped-mass scale."""
    extra = 2 if fraction else 0
    require(core % 2 == 1 and core + extra <= length, "Invalid core")
    scale = core + 2*fraction
    masses = [Fraction(1)]*core + [fraction]*extra
    masses += [Fraction(0)]*(length-len(masses))
    return [mass/scale for mass in masses]


def check_exact_constructions():
    fixed_support = continuum = 0
    for n in range(3, 42, 2):
        for budget in range(1, n+1):
            core = budget if budget % 2 else budget-1
            probability = consecutive_distribution(n, core, Fraction(0))
            require(sum(probability) == 1, "Support normalization")
            require(sum(mass > 0 for mass in probability) <= budget, "Support budget")
            require(min(high_pair_mass(probability)) == Fraction(core-1, 2*core),
                    "Odd-budget construction does not attain the exact minimum")
            fixed_support += 1
        for core in range(1, n-1, 2):
            for fraction in (Fraction(1, 11), Fraction(1, 4), Fraction(1, 2),
                             Fraction(4, 5), Fraction(9, 10), Fraction(1)):
                scale = core + 2*fraction
                probability = consecutive_distribution(n, core, fraction)
                require(sum(probability) == 1, "Entropy normalization")
                require(max(probability) == 1/scale, "Mass ceiling")
                require(min(high_pair_mass(probability)) == (scale-1)/(2*scale),
                        "Entropy construction does not attain the target")
                actual = -sum(float(mass)*log2(float(mass))
                              for mass in probability if mass)
                formula = log2(float(scale))-2*float(fraction/scale)*log2(float(fraction))
                require(abs(actual-formula) < 5e-13, "Entropy formula")
                continuum += 1
    print(f"{fixed_support} support constructions checked exactly")
    print(f"{continuum} entropy constructions checked with exact pair masses")


def check_exhaustive_support_lp():
    """One LP per support set, rotating one supported site to index zero."""
    count = 0
    for n in (3, 5, 7, 9, 11):
        high = np.array([[((pair-shift) % n) % 2 for shift in range(n)]
                         for pair in range(n)], dtype=float)
        for size in range(1, n+1):
            expected = (size-1)/(2*size) if size % 2 else (size-2)/(2*(size-1))
            best = -1.
            for tail in combinations(range(1, n), size-1):
                support = (0, *tail)
                inequalities = np.column_stack((-high[:, support], np.ones(n)))
                result = linprog([0.]*size+[-1.], A_ub=inequalities, b_ub=np.zeros(n),
                                 A_eq=[[1.]*size+[0.]], b_eq=[1.],
                                 bounds=[(0., 1.)]*(size+1), method="highs")
                require(result.success, "LP solver failure")
                gaps = np.diff([*support, n])
                odd_gaps = sum(gaps % 2)
                fixed_support_optimum = (odd_gaps-1)/(2*odd_gaps)
                require(abs(result.x[-1]-fixed_support_optimum) < 5e-10,
                        "Prescribed-support gap bound disagrees")
                best = max(best, result.x[-1])
                count += 1
            require(abs(best-expected) < 5e-10, "Exhaustive support optimum differs")
    print(f"{count} LPs checked every cyclic support up to length eleven")


def check_majorization():
    rng = Random(91551)
    samples = 0
    for n in range(3, 32, 2):
        for _ in range(100):
            masses = [rng.randrange(20) for _ in range(n)]
            if not sum(masses):
                continue
            probability = [Fraction(mass, sum(masses)) for mass in masses]
            target = min(high_pair_mass(probability))
            scale = 1/(1-2*target)
            core = min(n, 2*((int(scale)-1)//2)+1)
            fraction = (scale-core)/2
            optimum = consecutive_distribution(n, core, fraction)
            lhs, rhs = Fraction(0), Fraction(0)
            for mass, optimal_mass in zip(sorted(probability, reverse=True), optimum):
                lhs += mass
                rhs += optimal_mass
                require(lhs <= rhs, "Majorization failed at an exact partial sum")
            require(lhs == rhs == 1, "Complete masses are inconsistent")
            samples += 1
    print(f"{samples} seeded distributions checked for exact majorization")


def imbalance_bound(sites, labels):
    bound = labels % 2
    while sites*bound < labels:
        bound += 2
    return bound


def seed_distribution(sites, labels):
    bound = imbalance_bound(sites, labels)
    low_count = (sites*bound-labels)//2
    low_indices = {2*j for j in range(low_count)} if bound == 1 else set(range(low_count))
    imbalance = [bound-2 if i in low_indices else bound for i in range(sites)]
    counts = [(imbalance[i]+imbalance[i-1])//2 for i in range(sites)]
    require(min(counts) >= 0 and sum(counts) == labels, "Fair-seed construction")
    return counts


def compositions(total, length):
    if length == 1:
        yield (total,)
        return
    for first in range(total+1):
        for tail in compositions(total-first, length-1):
            yield (first, *tail)


def check_fair_seed():
    witnesses = exhaustive = 0
    for n in range(3, 30, 2):
        for labels in range(1, 151):
            counts = seed_distribution(n, labels)
            minimum = min(high_pair_mass(counts))
            d = imbalance_bound(n, labels)
            require(labels-2*minimum == d, "Fair-seed imbalance is not attained")
            witnesses += 1
    for n, max_labels in ((3, 17), (5, 10), (7, 7), (9, 6), (11, 5)):
        for labels in range(1, max_labels+1):
            best = labels
            for counts in compositions(labels, n):
                best = min(best, labels-2*min(high_pair_mass(counts)))
                exhaustive += 1
            require(best == imbalance_bound(n, labels), "Exact fair-seed optimum differs")
    print(f"{witnesses} fair-seed constructions checked exactly")
    print(f"{exhaustive} fair-seed integer allocations exhaustively checked")


def examples():
    n, p = 5, 1/8
    h = pi /(2*n)
    epsilon = 4*p*(1-p)
    lo, hi = 1/sqrt(3), 1/sqrt(2)
    winding = sqrt((1+sqrt(1-epsilon*sin(h)**2))/n)
    for label, score in (("winding", winding),
                         ("three rotations", lo+(hi-lo)/3),
                         ("five rotations", lo+(hi-lo)*2/5)):
        print(f"Five qubits at p=1/8, {label}: {score:.9f}")


def check_physical_pentagon():
    n, p = 5, 1/8
    m = n//2
    i = np.arange(n)
    masses = np.where(i % 2, m-i//2, i//2)/(m*(m+1))
    reference = np.zeros(2**n)
    reference[0], reference[-1] = sqrt(1-p), sqrt(p)
    excitations = np.array([1 << (n-j-1) for j in i])
    holes = (2**n-1) ^ excitations
    states = np.arange(2**n).reshape((2,)*n)
    cuts = [np.moveaxis(states, (j, (j+1) % n), (0, 1)).reshape(4, -1)
            for j in i]
    responses = []
    for shift in i:
        codeword = np.zeros(2**n)
        codeword[excitations] = np.roll(np.sqrt((1-p)*masses), shift)
        codeword[holes] = np.roll((-1.)**i*np.sqrt(p*masses), shift)
        row = []
        for cut in cuts:
            cross = reference[cut] @ codeword[cut].T
            block = cross[np.ix_([0, 3], [1, 2])]
            row.append(np.linalg.svd(block, compute_uv=False).sum())
        responses.append(row)
    low, high = 1/sqrt(m+1), 1/sqrt(m)
    centre, half_range = (low+high)/2, (high-low)/2
    winding = sqrt((1+sqrt(1-4*p*(1-p)*sin(pi/(2*n))**2))/n)
    for bits in (9, 10):
        outcomes = 2**bits
        counts = seed_distribution(n, outcomes)
        observed = min(np.asarray(counts)/outcomes @ np.asarray(responses))
        predicted = centre-half_range*imbalance_bound(n, outcomes)/outcomes
        require(abs(observed-predicted) < 1e-13, "State-vector cap check failed")
        require((observed > winding) == (bits == 10), "Fair-bit threshold differs")
        print(f"Pentagon partial trace, {bits} seed bits: {observed:.9f}")


if __name__ == "__main__":
    check_exact_constructions()
    check_exhaustive_support_lp()
    check_majorization()
    check_fair_seed()
    examples()
    check_physical_pentagon()
