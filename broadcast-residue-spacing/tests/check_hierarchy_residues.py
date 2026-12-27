"""Independent spectral and dual-polygon computations for broadcast hierarchy spacing."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from collections import Counter
from functools import lru_cache
from itertools import chain
from math import hypot

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.spatial import ConvexHull


@lru_cache(maxsize=None)
def occupations(total, length, lower=1):
    """Enumerate sorted positive compositions."""
    if length == 1:
        return ((total,),) if total >= lower else ()
    return tuple(chain.from_iterable(
        ((first, *tail) for tail in occupations(total - first, length - 1, first))
        for first in range(lower, total // length + 1)
    ))


@lru_cache(maxsize=None)
def occupation_data(d, k):
    counts = np.asarray(occupations(k + d - 1, d))
    roots = np.sqrt(counts)
    return np.eye(d)[None] * counts[:, None], roots[:, None] * roots[:, :, None] / d


def exhaustive_support(d, k, normal):
    pop, bell = occupation_data(d, k)
    u, w = normal
    return max(0., np.linalg.eigvalsh(u * pop + w * bell).max()) / k


def grouped_support(d, counts, normal):
    u, w = normal
    groups = sorted(Counter(counts).items())
    n, multiplicity = np.asarray(groups).T
    a = u*n + w*n*multiplicity/d
    if len(groups) == 1:
        largest = a[0]
    elif len(groups) == 2:
        off = w * np.sqrt(np.prod(n * multiplicity)) / d
        largest = (a.sum() + hypot(a[0]-a[1], 2*off)) / 2
    else:
        root = np.sqrt(n * multiplicity)
        largest = np.linalg.eigvalsh(np.diag(u*n) + w * np.outer(root, root) / d)[-1]
    return max(0., largest, *(u * n[multiplicity > 1])) if (multiplicity > 1).any() else max(0., largest)


@lru_cache(maxsize=None)
def relevant_counts(d, k):
    total = k + d - 1
    a, r = divmod(total, d)
    b, s = divmod(k + 1, 2)
    return (
        (k,) + (1,) * (d - 1),
        (a,) * (d - r) + (a + 1,) * r,
        (b, b+s) + (1,) * (d-2),
    )


def reduced_support(d, k, normal):
    return max(grouped_support(d, counts, normal) for counts in relevant_counts(d, k)) / k


def dual_polygon(d, metric):
    """Use (P,F) dual coordinates and compute hull from raw probe contrasts."""
    unit = (1., 0.)
    if metric == 'one-way':
        scores = [unit] + [((r * (d-r)) / ((r + 1)*(d-1)), -d*r / ((r + 1)*(d-1))) for r in range(1, d)]
    elif metric == 'separable':
        scores = [unit, (-1/d, 1.), (1-1/d, -1.)]
    elif metric == 'diamond':
        scores = [unit, (0., 1.), (1., -1.)]
    else:
        raise ValueError(metric)
    scores = np.asarray(scores)
    symmetric = np.r_[scores, -scores]
    return symmetric[ConvexHull(symmetric).vertices]


def optimize_gap(d, k, metric, stride=1, support=reduced_support, mesh=25):
    """Search every polygon edge, checking endpoints and refining all sampled peaks."""
    polygon = dual_polygon(d, metric)
    factor = d*k*(k+stride)/((d-1)*stride)
    best = (-1., np.zeros(2))
    for a, b in zip(polygon, np.roll(polygon,-1,axis=0)):
        def gap(t):
            direction = a + t * (b-a)
            return factor * (support(d, k, direction) - support(d, k+stride, direction))

        # The finite signed-support crossover can sit between regular mesh points.
        breaks = [0., 1.]
        slopes = (0., 1., 1/d, *((2 - 2*(d-2)/(n-1)) / d for n in (k, k+stride)))
        for slope in slopes:
            start, end = (a[0] + slope*a[1]), (b[0] + slope*b[1])
            if start*end < 0:
                breaks.append(start / (start-end))
        if a[1]*b[1] < 0:
            breaks.append(a[1] / (a[1]-b[1]))
        breaks.sort()
        nodes = np.unique(np.concatenate([
            np.linspace(start, end, mesh) for start, end in zip(breaks, breaks[1:])
        ]))
        values = [gap(t) for t in nodes]
        for j in range(len(nodes)):
            if values[j] > best[0]:
                best = values[j], a + nodes[j] * (b-a)
        for j in range(1, len(nodes)-1):
            if values[j-1] <= values[j] >= values[j+1] and values[j] > best[0] - 0.02:
                fit = minimize_scalar(lambda t: -gap(t), bounds=(nodes[j-1], nodes[j+1]),
                                      method='bounded', options={'xatol':1e-9})
                if -fit.fun > best[0]:
                    best = -fit.fun, a + fit.x * (b-a)
    return best


def main():
    rng = np.random.default_rng(482573)
    cases, largest = 0, 0.
    for d in range(2, 8):
        for k in range(2, 17):
            for direction in rng.normal(size=(42,2)):
                exact = exhaustive_support(d,k,direction)
                discrepancy = abs(reduced_support(d,k,direction)-exact)
                largest = max(largest, discrepancy)
                assert discrepancy < 1e-12
                cases += 1
    print(f'{cases} exhaustive occupation supports matched grouped spectra; max error {largest:.2g}')

    for d in range(2, 6):
        for k in range(2, 13):
            for metric in ('diamond','one-way','separable'):
                large, angle = optimize_gap(d,k,metric,support=exhaustive_support,mesh=11)
                reduced, _ = optimize_gap(d,k,metric,mesh=11)
                assert abs(large-reduced) < 1e-8, (d,k,metric,large,reduced,angle)
                if metric == 'diamond':
                    assert abs(large-1.) < 1e-10
    print('132 exhaustive occupation / dual-edge optima cross-checked on adjacent levels')

    print('Checked the two concrete qutrit windows:')
    for stride in (1,2):
        for metric in ('one-way','separable'):
            result, normal = optimize_gap(3,100,metric,stride,mesh=45)
            print(f'k=100, ell={100+stride}, {metric}: normalized gap {result:.10f}, '
                  f'dual normal ({normal[0]:.8f}, {normal[1]:.8f})')

    max_one_way, max_sep, finite_residual = 0., 0., 0.
    finite_cases = 0
    for d in range(2, 11):
        for stride in (1,2,3,5):
            for r in range(d):
                k=d*(10000//d)+(r+1)%d
                local, local_normal = optimize_gap(d, k, 'one-way', stride, mesh=12)
                sep, sep_normal = optimize_gap(d, k, 'separable', stride, mesh=12)
                if d == 2:
                    expected_local = 3-np.sqrt(5) if stride == 1 and r == 0 else 2/3
                    expected_sep = expected_local
                else:
                    expected_local = 1-1/(d-1)**2
                    if stride == 1 and r == 0:
                        expected_local = 1-1/d**2
                    elif d == 3 and stride == 2 and r == 0:
                        expected_local = (11-2*np.sqrt(10))/6
                    expected_sep = 1.
                max_one_way = max(max_one_way, abs(local-expected_local))
                max_sep = max(max_sep, abs(sep-expected_sep))
                assert abs(local-expected_local) < .004,(d,r,stride,local,expected_local,local_normal)
                assert abs(sep-expected_sep) < .004,(d,r,stride,sep,expected_sep,sep_normal)
                if d >= 3:
                    ell = k + stride
                    mu = 2 - 2*(d-2)/(ell-1)
                    trial = np.array((mu/d, -1.))
                    if d == 3:
                        dual_one = 1 + (mu-1)/d
                    else:
                        dual_one = 1 + (mu-1)/(d*(d-2))
                    factor = d*k*ell/((d-1)*stride)
                    exact_trial = factor * (
                        grouped_support(d, (k,) + (1,)*(d-1), trial)/k
                        - grouped_support(d, (ell,) + (1,)*(d-1), trial)/ell
                    )
                    sep_gap = abs(exact_trial-sep)
                    finite_residual = max(finite_residual, sep_gap)
                    assert sep_gap < 4e-6, (d,k,ell,'SEP',sep,exact_trial,sep_normal)
                    finite_cases += 1
                    if d >= 4 and (stride != 1 or r != 0):
                        exact_trial /= dual_one
                        one_gap = abs(exact_trial-local)
                        finite_residual = max(finite_residual, one_gap)
                        assert one_gap < 4e-6, (d,k,ell,'one-way',local,exact_trial,local_normal)
                        finite_cases += 1
                if d <= 4 and stride <= 2:
                    print(f'd={d} r={r} stride={stride}: one={local:.8f}, sep={sep:.8f}')
    print(f'432 high-count norm comparisons; max residual {max_one_way:.4g} one-way, {max_sep:.4g} SEP')
    print(f'{finite_cases} exact signed-crossover targets checked; worst numerical gap {finite_residual:.3g}')


if __name__ == '__main__':
    main()
