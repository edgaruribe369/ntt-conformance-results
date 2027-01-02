# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check the negative real coherence bound against independent SDP cuts."""
from fractions import Fraction
from itertools import permutations, product
from math import sqrt

import numpy as np
from scipy.optimize import brentq, linprog

from check_extension_cones import full_extension_blocks


def partitions(total, slots, largest):
    """Yield decreasing nonnegative occupations of a fixed total."""
    if slots == 0:
        if total == 0:
            yield ()
        return
    for lead in range(min(total, largest), (total + slots - 1)//slots - 1, -1):
        for tail in partitions(total - lead, slots - 1, lead):
            yield (lead, *tail)


def occupation_operators(dimension, copies):
    identity = np.eye(dimension)
    off_diagonal = np.ones((dimension, dimension)) - identity
    return [(off_diagonal, identity, np.diag(copies/(1+np.asarray(n)) - 1))
            for n in partitions(copies-1, dimension, copies-1)]


def full_operators(dimension, copies):
    """Construct the entire extension witness in computational-basis charge blocks."""
    size = dimension**2
    match = np.arange(dimension) * (dimension+1)
    unequal = np.setdiff1d(np.arange(size), match)
    pair_count = dimension*(dimension-1)//2
    return [(block[:, :, size:size+pair_count].sum(axis=2).real,
             block[:, :, match].sum(axis=2).real,
             block[:, :, unequal].sum(axis=2).real)
            for block in full_extension_blocks(dimension, copies)]


def numeric_bound(operators, dimension, population_ratio, scale):
    """Bracket the lowest feasible c/t using LP outer bounds and PSD shifts."""
    constraints = []
    rhs = []
    objective = [population_ratio/(dimension-1), 1]
    for _ in range(100):
        result = linprog(objective, A_ub=constraints or None, b_ub=rhs or None,
                         bounds=(0, None), method="highs",
                         options={"primal_feasibility_tolerance": 1e-10,
                                  "dual_feasibility_tolerance": 1e-10})
        if not result.success:
            raise RuntimeError(result.message)
        u, v = result.x
        deficit = 0.0
        for fixed, diagonal_a, diagonal_t in operators:
            if not fixed.any():
                continue
            matrix = fixed + u*diagonal_a + v*diagonal_t
            values, vectors = np.linalg.eigh(matrix)
            deficit = max(deficit, -values[0])
            for index in np.flatnonzero(values < -2e-11):
                vector = vectors[:, index]
                constraints.append([-vector @ diagonal_a @ vector,
                                    -vector @ diagonal_t @ vector])
                rhs.append(vector @ fixed @ vector)
        # Adding delta to u alone can fail to shift an arbitrary full
        # Hilbert block. Adding delta to both variables shifts every block.
        shift = (deficit + 1e-12) / scale
        bound_width = shift*(1+objective[0])
        if bound_width < 6e-8:
            return -result.fun-bound_width, -result.fun
    raise RuntimeError("failed to bracket the coherence boundary")


def split_point(dimension, copies, q):
    middle = copies//2
    occupation = np.array([middle+1, middle] + [1]*(dimension-2))
    vector = occupation / (q-occupation)
    squared_norm = vector @ vector
    population = vector**2 @ (copies/occupation - 1)
    return ((dimension-1)*squared_norm/population,
            (vector.sum()**2-squared_norm)/population)


def lower_end_q(dimension, copies):
    middle = copies//2
    def equation(q):
        return -(middle+1)/(q-middle-1) - middle/(q-middle) - (dimension-2)/(q-1)
    return brentq(equation, middle+1e-10, middle+0.5, xtol=5e-15)


def analytic_bound(dimension, copies, x):
    high = (dimension-2)/(copies-1) - 2*sqrt(
        max(0.0, (x-(dimension-1)/(copies-1))/(copies-1)))
    if dimension > copies:
        breakpoint = dimension*(dimension-1)/(copies-1)
        return -x/(dimension-1) if x <= breakpoint else high
    upper_break = (dimension-1 + copies**2)/(copies-1)
    if x >= upper_break:
        return high
    penalty = (copies+1)*(copies+1-dimension)/(copies*(copies-1))
    if copies % 2:
        lower_break = (dimension-1)*(copies+1)/(copies-1)
        return -x/(dimension-1) if x <= lower_break else -x/copies-penalty
    q_floor = lower_end_q(dimension, copies)
    q_limit = (copies+1)/2
    first_x, _ = split_point(dimension, copies, q_floor)
    second_x, _ = split_point(dimension, copies, q_limit)
    if x <= first_x:
        return -x/(dimension-1)
    if x >= second_x:
        return -x/copies-penalty
    q = brentq(lambda z: split_point(dimension, copies, z)[0]-x,
               q_floor, q_limit, xtol=5e-15)
    return split_point(dimension, copies, q)[1]


def check_occupation_branches():
    tested = 0
    d_values = (2, 3, 4, 5, 6, 8)
    for k in (2, 3, 4, 5, 6, 8, 10, 13):
        for d in d_values:
            ops = occupation_operators(d, k)
            scale = 1
            candidates = [0.5, 2.0, float(d), float(k), 2.0*(d+k)]
            if d <= k and not k % 2:
                q_floor = lower_end_q(d, k)
                q_limit = (k+1)/2
                candidates.extend(split_point(d, k, q)[0]
                                  for q in np.linspace(q_floor, q_limit, 5))
            for x in candidates:
                expected = analytic_bound(d, k, x)
                lo, hi = numeric_bound(ops, d, x, scale)
                assert lo-8e-9 <= expected <= hi+8e-9, (d, k, x, expected, lo, hi)
                tested += 1
    print(f"Verified {tested} negative-boundary points by complete occupation-spectrum cuts")


def check_full_branches():
    cases = ((2, 4, 2.0), (2, 6, 2.0), (3, 4, 16/3), (3, 4, 3.55),
             (3, 5, 14/3), (3, 6, 2.8), (3, 6, 3.5), (4, 4, 5.0),
             (5, 3, 12.0))
    for d, k, x in cases:
        expected = analytic_bound(d, k, x)
        lo, hi = numeric_bound(full_operators(d, k), d, x, k)
        assert lo-8e-9 <= expected <= hi+8e-9, (d, k, x, expected, lo, hi)
    print(f"Verified {len(cases)} negative-boundary points with the full extension operator")


def extended_marginal(occupation, vector):
    dimension = len(vector)
    copies = 1 + sum(occupation)
    state = np.zeros((dimension,) * (copies+1))
    strings = list(product(range(dimension), repeat=copies))
    for label, amplitude in enumerate(vector):
        histogram = list(occupation)
        histogram[label] += 1
        allowed = [string for string in strings
                   if all(string.count(i) == count for i, count in enumerate(histogram))]
        for string in allowed:
            state[(label, *string)] = amplitude*sqrt(copies/((occupation[label]+1)*len(allowed)))
    for axis in range(2, copies+1):
        assert np.allclose(state, state.swapaxes(1, axis))
    flattened = state.reshape(dimension**2, -1)
    return flattened @ flattened.T


def adjust_to_all_permutations(occupation, vector):
    return np.mean([extended_marginal(np.asarray(occupation)[list(order)],
                                     np.asarray(vector)[list(order)])
                    for order in permutations(range(len(vector)))], axis=0)


def check_qutrit_example():
    first = adjust_to_all_permutations((3, 0, 0), (-4, 1, 1))
    second = adjust_to_all_permutations((2, 1, 0), (-9, 6, 1)) / 11
    rho = ((29/40)*first + (11/40)*second) / 22
    p = 13/22
    matched = [0, 4, 8]
    source = np.zeros((9, 9))
    source[np.ix_(matched, matched)] = -1/6
    source[matched, matched] = 1/3
    expected = p*source + (1-p)*np.eye(9)/9
    assert np.allclose(rho, expected)
    assert abs(np.trace(rho)-1) < 1e-12
    assert abs(analytic_bound(3, 4, 16/3) + 13/6) < 1e-12
    assert abs(analytic_bound(3, 5, 14/3) + 11/6) < 1e-12
    print("Direct four-copy marginal and exact 13/22 and 11/20 white-noise thresholds checked")


def check_even_curve_example():
    q = Fraction(27, 11)
    occupation = (3, 2, 1)
    vector = [m/(q-m) for m in occupation]
    squared_norm = sum(y*y for y in vector)
    population = sum((Fraction(4, m)-1)*y*y for m, y in zip(occupation, vector))
    x = 2*squared_norm/population
    c = (sum(vector)**2-squared_norm)/population
    assert x == Fraction(15894, 4897)
    assert c == Fraction(-7920, 4897)
    assert c + x/5 + Fraction(9, 10) == Fraction(-3339, 48970)
    print("Exact curved point and five-copy witness gap checked")


if __name__ == "__main__":
    check_occupation_branches()
    check_full_branches()
    check_qutrit_example()
    check_even_curve_example()
