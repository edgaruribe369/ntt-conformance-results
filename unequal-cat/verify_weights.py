"""Construct perfect-recovery signals and check uniform single-erasure scores."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from collections import defaultdict
from cmath import exp
from itertools import combinations
from math import ceil, comb, floor, pi, sqrt

import numpy as np


def component_policy(full, partial, free, p):
    """Amplitudes on component color words, or None if recovery is impossible.

    Full components can be erased in their entirety. Partial components
    are erased only through strict subsets. Free components are never erased.
    """
    f, u, z = map(len, (full, partial, free))
    active = set(full) | set(partial)
    universe = active | set(free)
    tolerance = 1e-12

    if z:
        if len(active) >= 2 or not full:
            color = active
        elif z >= 2:
            color = active | {free[0]}
        else:
            return None
        return {frozenset(color): sqrt(p), frozenset(universe-color): sqrt(1-p)}

    if not f:
        lower = 1/u
        if not lower-tolerance <= p <= 1-lower+tolerance:
            return None
        if u == 2:
            return {frozenset([j]): 1/sqrt(2) for j in partial}
        theta = max(0, min(1, (p-lower)/(1-2*lower)))
        return {
            **{frozenset([j]): sqrt((1-theta)/u) for j in partial},
            **{frozenset(universe-{j}): sqrt(theta/u) for j in partial},
        }

    if f == 1:
        if u < 2:
            return None
        lower = 1/u
        if not lower-tolerance <= p <= 1-lower+tolerance:
            return None
        mean = min(u-1, max(1, p*u))
        k = floor(mean)
        layer_mass = {k: 1-(mean-k)}
        if mean != k:
            layer_mass[ceil(mean)] = mean-k
        amplitudes = {}
        for k, mass in layer_mass.items():
            count = comb(u, k)
            for j, subset in enumerate(combinations(partial, k)):
                amplitudes[frozenset(subset)] = sqrt((1-p)*mass/count)
                amplitudes[frozenset((*subset, full[0]))] = (
                    sqrt(p*mass/count)*exp(2j*pi*j/count)
                )
        return amplitudes

    lower = 1/(u+f/2)
    if not lower-tolerance <= p <= 1-lower+tolerance:
        return None
    lower_words = {frozenset([j]): lower for j in partial}
    lower_words.update({frozenset(pair): lower/(f-1)
                        for pair in combinations(full, 2)})
    theta = (p-lower)/(1-2*lower) if lower < 0.5 else 0
    theta = max(0, min(1, theta))
    amplitudes = defaultdict(complex)
    low_orbit = set()
    if (u, f) == (0, 5):
        low_orbit = {frozenset(full[(i+j) % 5] for j in (0, 1, 2)) for i in range(5)}
    for word, probability in lower_words.items():
        partner = frozenset(universe - word)
        sign = 1
        if (u, f) == (0, 5) and partner not in low_orbit:
            sign = -1
        if (u, f) == (1, 3) and not partner.intersection(partial):
            sign = -1
        amplitudes[word] += sqrt((1-theta)*probability)
        amplitudes[partner] += sign*sqrt(theta*probability)
    return dict(amplitudes)


def verify_component_policy(amplitudes, full, partial, free, p):
    tol = 1e-11
    universe = set(full) | set(partial) | set(free)
    if not abs(sum(abs(c)**2 for c in amplitudes.values())-1) < tol:
        raise ArithmeticError("Signal is not normalized")
    for word, c in amplitudes.items():
        if abs(c) <= tol:
            continue
        complement = universe-word
        if not word or not complement:
            raise ArithmeticError("Signal contains a constant word")
        if any(word == {j} or complement == {j} for j in full):
            raise ArithmeticError("Signal has a constant surviving word")
    for j in set(full) | set(partial):
        marginal = sum(abs(c)**2 for word, c in amplitudes.items() if j in word)
        if abs(marginal-p) > tol:
            raise ArithmeticError("Erased marginal has the wrong branch weight")
    for j in full:
        cross = sum(c.conjugate()*amplitudes.get(frozenset(word | {j}), 0)
                    for word, c in amplitudes.items() if j not in word)
        if abs(cross) > tol:
            raise ArithmeticError("Full-component exterior cross term survives")


def complete_graph_phases(n):
    phases = np.zeros((n, n), dtype=complex)
    if n % 2:
        for offset in range(1, (n-1)//2+1):
            phase = exp(2j*pi*(offset-1)/((n-1)//2))
            for left in range(n):
                right = (left+offset) % n
                phases[left, right] = phases[right, left] = phase
    else:
        modulus = n-1
        for r in range(modulus):
            phase = exp(2j*pi*r/modulus)
            phases[r, n-1] = phases[n-1, r] = phase
            for j in range(1, n//2):
                left, right = (r+j) % modulus, (r-j) % modulus
                phases[left, right] = phases[right, left] = phase
    if np.max(abs(phases.sum(1))) > 1e-11:
        raise ArithmeticError("Edge phases do not sum to zero")
    return phases


def single_deletion(n, p):
    """Optimal amplitude and one signal for p<=1/2 and n>=4."""
    if p >= 2/n:
        return 1., component_policy(list(range(n)), [], [], p)
    phase = complete_graph_phases(n)
    t = min(1., 2*p*(n-1)/(1+p))
    signal = {frozenset([j]): sqrt((1-t)/n) for j in range(n)}
    for i, j in combinations(range(n), 2):
        signal[frozenset((i, j))] = phase[i, j]*sqrt(t/comb(n, 2))
    amplitude = sqrt((1-p)*(n-1-t)/n)+sqrt(2*p*t/n)
    return amplitude, signal


def amplitude_from_rows(signal, sites, erased, p):
    """Compute the trace norm directly from the two exterior rows."""
    survivor = set(range(sites))-set(erased)
    rows = [{}, {}]
    outside = set(erased)
    for word, value in signal.items():
        row = int(outside <= word)
        if not row and word & outside:
            continue
        kept = frozenset(word & survivor)
        if not kept or not survivor-kept:
            continue
        rows[row][kept] = value
    aa = (1-p)*sum(abs(c)**2 for c in rows[0].values())
    bb = p*sum(abs(c)**2 for c in rows[1].values())
    ab = sqrt(p*(1-p))*sum(c.conjugate()*rows[1].get(word, 0)
                           for word, c in rows[0].items())
    return sqrt(aa+bb+2*sqrt(max(0, aa*bb-abs(ab)**2)))


def check_component_policy():
    successful = impossible = 0
    for f in range(9):
        for u in range(9-f):
            for z in range(9-f-u):
                if f+u < 1:
                    continue
                full = list(range(f))
                partial = list(range(f, f+u))
                free = list(range(f+u, f+u+z))
                parameters = set(np.linspace(.01, .99, 25)) | {.5}
                low = (1/u if u else 2) if f < 2 else 1/(u+f/2)
                if 0 < low < 1:
                    parameters.update([low, 1-low])
                for p in sorted(parameters):
                    amplitudes = component_policy(full, partial, free, p)
                    if amplitudes is None:
                        impossible += 1
                    else:
                        verify_component_policy(amplitudes, full, partial, free, p)
                        successful += 1
    print(f"{successful} explicit perfect signals passed, {impossible} settings excluded")


def check_single_deletion():
    count = 0
    for n in range(4, 13):
        parameters = {*np.linspace(.001, .5, 19), 1/(2*n-3), 2/n}
        for p in parameters:
            target, signal = single_deletion(n, p)
            actual = sum(amplitude_from_rows(signal, n, {i}, p)
                         for i in range(n))/n
            if abs(actual-target) > 1e-11:
                raise ArithmeticError("Trace norm differs from optimal curve")
            count += 1
    print(f"{count} optimal single-deletion scores checked against trace norms")
    for p in (.1, .25, .5):
        print(f"n=4, p={p:g}, H={single_deletion(4, p)[0]:.11f}")


def check_larger_uniform_deletions():
    count = 0
    for n in range(5, 11):
        universe = set(range(n))
        for size in range(2, n-2):
            for p in (0.02, 0.2, 0.5):
                signal = {frozenset([j]): sqrt((1-p)/n) for j in universe}
                signal.update({frozenset(universe-{j}): sqrt(p/n) for j in universe})
                target = sqrt((n-size)/n)
                for pattern in combinations(range(n), size):
                    actual = amplitude_from_rows(signal, n, set(pattern), p)
                    if abs(actual-target) > 1e-11:
                        raise ArithmeticError("Uniform multi-deletion score is incorrect")
                    count += 1
    print(f"{count} uniform multi-deletion trace-norm checks passed")


def check_direct_tensor():
    count = 0
    for n in range(4, 9):
        for p in (.001, .101, 1/(2*n-3), .2, 2/n, .499, .5):
            target, signal = single_deletion(n, p)
            u = np.zeros(2**n)
            u[0], u[-1] = sqrt(1-p), sqrt(p)
            v = np.zeros(2**n, dtype=complex)
            for word, coefficient in signal.items():
                v[sum(1 << (n-1-j) for j in word)] = coefficient
            for lost in range(n):
                a = np.moveaxis(u.reshape([2]*n), lost, -1).reshape(-1, 2)
                b = np.moveaxis(v.reshape([2]*n), lost, -1).reshape(-1, 2)
                reduced = (a @ b.conj().T)[:, 1:-1]
                amplitude = np.linalg.svd(reduced, compute_uv=False).sum()
                if abs(amplitude-target) > 1e-10:
                    raise ArithmeticError("Full tensor partial trace differs from exact score")
                count += 1
    print(f"{count} full tensor partial-trace and SVD checks passed")


if __name__ == "__main__":
    check_component_policy()
    check_single_deletion()
    check_larger_uniform_deletions()
    check_direct_tensor()
