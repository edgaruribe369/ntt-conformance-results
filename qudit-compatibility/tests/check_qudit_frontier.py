"""Validate the qudit broadcast frontier by eigenspectra and Choi traces."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from collections import Counter
from itertools import permutations
from math import factorial, sqrt

import numpy as np


def compositions(total, length, lower=1):
    """Every partition into positive integers in increasing order."""
    if length == 1:
        if total >= lower:
            yield (total,)
        return
    for first in range(lower, total//length+1):
        for rest in compositions(total-first, length-1, first):
            yield (first, *rest)


def extremes(dimension, count):
    quotient, remainder = divmod(count+dimension-1, dimension)
    balanced = (quotient,)*(dimension-remainder) + (quotient+1,)*remainder
    extreme = (1,)*(dimension-1) + (count,)
    return balanced, extreme


def support(counts, slope):
    weights = np.asarray(counts, dtype=float)
    roots = np.sqrt(weights)
    operator = np.outer(roots, roots) + (slope-1)*np.diag(weights)
    return np.linalg.eigvalsh(operator)[-1]


def verify_spectra():
    slopes = (-30., -10., -6., -4., -3., -2., -1., -.125, .5, .99,
              1., 1.001, 1.1, 2., 6., 50.)
    comparisons = 0
    max_error = 0.
    for dimension in range(2, 8):
        for count in range(2, 18):
            balanced, extreme = extremes(dimension, count)
            total = count+dimension-1
            for slope in slopes:
                expected = support(balanced if slope <= 1 else extreme, slope)
                expected = max(0., expected)
                actual = max(0., *(support(counts, slope)
                                   for counts in compositions(total, dimension)))
                max_error = max(max_error, abs(actual-expected))
                assert abs(actual-expected) < 2e-10
                comparisons += 1
    print(f"{comparisons} support cases checked over every charge shape; "
          f"largest discrepancy {max_error:.2g}")


def branch_data(dimension, count, p):
    """Return branch, scaled coherence, and a mixture of charge vectors."""
    balanced, extreme = (np.asarray(n, dtype=int) for n in extremes(dimension, count))
    harmonic = dimension/np.sum(1/balanced)
    balanced_quadratic = np.dot(balanced, balanced)/np.sum(balanced)
    extreme_quadratic = np.dot(extreme, extreme)/np.sum(extreme)
    if p <= harmonic:
        fractions = 1/balanced
        amplitude = np.sqrt(fractions/np.sum(fractions))
        return "complete positivity", (dimension-1)*p, [
            (p/harmonic, balanced, amplitude), (1-p/harmonic, None, None)]
    if p <= balanced_quadratic:
        regime = "balanced"
        occupations = balanced
    elif p <= extreme_quadratic:
        regime = "line"
        weight = (p-balanced_quadratic)/(extreme_quadratic-balanced_quadratic)
        return regime, count+dimension-1-p, [
            (1-weight, balanced, np.sqrt(balanced/np.sum(balanced))),
            (weight, extreme, np.sqrt(extreme/np.sum(extreme)))]
    else:
        regime = "extreme"
        occupations = extreme
    high = occupations == max(occupations)
    low_count = min(occupations)
    high_count = max(occupations)
    high_mass = (p-low_count)/(high_count-low_count)
    amplitudes = np.sqrt(np.where(high, high_mass/np.sum(high),
                                  (1-high_mass)/np.sum(~high)))
    value = np.dot(np.sqrt(occupations), amplitudes)**2-p
    return regime, value, [(1., occupations, amplitudes)]


def verify_curve_support():
    cases = 0
    for dimension in range(2, 8):
        for count in range(2, 13):
            balanced, extreme = (np.asarray(n) for n in extremes(dimension, count))
            low = dimension/np.sum(1/balanced)
            middle = np.dot(balanced, balanced)/np.sum(balanced)
            high = np.dot(extreme, extreme)/np.sum(extreme)
            for branch, start, end, occupations in (
                    ("balanced", low, middle, balanced),
                    ("extreme", high, count, extreme)):
                if end-start < 1e-12:
                    continue
                lower_value = int(min(occupations))
                upper_value = int(max(occupations))
                weight_low = lower_value*np.sum(occupations == lower_value)
                weight_high = upper_value*np.sum(occupations == upper_value)
                for relative in (.09,.33,.67,.91):
                    p = (1-relative)*start + relative*end
                    mass = (p-lower_value)/(upper_value-lower_value)
                    slope = 1 - (weight_high-weight_low +
                        sqrt(weight_low*weight_high)*(1-2*mass)/
                        sqrt(mass*(1-mass)))/(upper_value-lower_value)
                    label, value, _ = branch_data(dimension, count, p)
                    assert label == branch
                    maximum = max(0., *(support(weights, slope)
                        for weights in compositions(sum(occupations), dimension)))
                    assert abs(value+slope*p-maximum) < 3e-11
                    cases += 1
    print(f"{cases} curved-branch tangents match the full spectral support")


def words(dimension, length):
    return np.indices((dimension,)*length).reshape(length,-1).T


def charge_vector(dimension, count, occupations, amplitudes):
    """Raw normalized Choi vector for one excitation-charge sector."""
    length = dimension**count
    result = np.zeros((dimension, length))
    if occupations is None:
        result[0, sum(dimension**power for power in range(count))] = 1
    else:
        output_words = words(dimension, count)
        one_hot = np.eye(dimension, dtype=int)[output_words]
        populations = one_hot.sum(axis=1)
        residual = occupations-1
        for symbol in range(dimension):
            target = residual.copy()
            target[symbol] += 1
            mask = np.all(populations == target, axis=1)
            result[symbol,mask] = amplitudes[symbol]/sqrt(np.sum(mask))
    return result.ravel()


def choi_factor(dimension, count, mixture):
    """Factor of whole normalized Choi, including all relabelings."""
    all_words = words(dimension, count+1)
    digit_values = dimension**np.arange(count,-1,-1)
    factor = []
    permutation_count = factorial(dimension)
    for weight, occupation, amplitude in mixture:
        if weight == 0.:
            continue
        vector = charge_vector(dimension, count, occupation, amplitude)
        factor_scale = sqrt(weight/permutation_count)
        for permutation in permutations(range(dimension)):
            image = np.asarray(permutation)[all_words] @ digit_values
            component = np.zeros_like(vector)
            component[image] = factor_scale*vector
            factor.append(component)
    return np.column_stack(factor)


def marginal(dimension, count, factor, site):
    shape = (dimension,)*(count+1) + (-1,)
    tensor = np.moveaxis(factor.reshape(shape), site, 1).reshape(dimension**2,-1)
    return tensor @ tensor.T


def expected_choi(dimension, correct, coherence):
    wrong = (1-correct)/(dimension-1)
    joint = np.diag([correct if a == b else wrong for a in range(dimension)
                     for b in range(dimension)])
    for i in range(dimension):
        for j in range(dimension):
            if i != j:
                joint[i*(dimension+1),j*(dimension+1)] = coherence
    return joint/dimension


def verify_marginals():
    tally = Counter()
    for dimension, count in ((2,2),(2,3),(3,2),(3,3),(3,4),(3,5),(4,2),(4,3),(4,4)):
        balanced, extreme = (np.asarray(n) for n in extremes(dimension, count))
        harmonic = dimension/np.sum(1/balanced)
        middle = np.dot(balanced, balanced)/np.sum(balanced)
        end = np.dot(extreme, extreme)/np.sum(extreme)
        sites = (0., harmonic/2, harmonic, (harmonic+middle)/2, middle,
                 (middle+end)/2, end, (end+count)/2, float(count))
        for p in sorted(set(sites)):
            regime, value, mixture = branch_data(dimension, count, p)
            factor = choi_factor(dimension, count, mixture)
            assert abs(np.linalg.norm(factor)**2-1) < 2e-13
            correct, coherence = p/count, value/(count*(dimension-1))
            expected = expected_choi(dimension, correct, coherence)
            for site in range(1,count+1):
                actual = marginal(dimension, count, factor, site)
                assert np.max(np.abs(actual-expected)) < 2e-13
                reshaped = actual.reshape((dimension,)*4)
                assert np.max(np.abs(np.trace(reshaped, axis1=1, axis2=3)
                                     - np.eye(dimension)/dimension)) < 2e-13
                tally[regime] += 1
    print(f"{sum(tally.values())} full-basis Choi marginals checked")
    print("Branch counts:", dict(sorted(tally.items())))


def verify_known_and_depth_examples():
    for dimension in range(2,8):
        for count in range(2,18):
            return_rate = (2*count+dimension-1)/(count*(dimension+1))
            depolarizing = (count+dimension)/(count*(dimension+1))
            _, value, _ = branch_data(dimension, count, count*return_rate)
            assert abs(value/(count*(dimension-1))-depolarizing) < 1e-13
    print("96 universal depolarizing benchmark points pass")
    for count in (100,101):
        _, value, _ = branch_data(3, count, count*.75)
        ceiling = value/(2*count)
        assert (.135 <= ceiling + 1e-14) == (count == 100)
        print(f"Qutrit P=.75, k={count}: coherence ceiling {ceiling:.9f}")


def main():
    verify_spectra()
    verify_curve_support()
    verify_marginals()
    for count in (2,3):
        _, value, _ = branch_data(3, count, count*5/9)
        ceiling = value/(2*count)
        print(f"Qutrit P=5/9, k={count}: coherence ceiling {ceiling:.9f}")
        assert (11/20 <= ceiling) == (count == 2)
    verify_known_and_depth_examples()


if __name__ == "__main__":
    main()
