"""Validate exact independent-input and separable single-use benchmarks."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from functools import lru_cache
from math import sqrt

import numpy as np
from scipy.optimize import linprog, minimize


def positions(d):
    """Each row is the linear change in one physical binary probe."""
    return np.array([(1, 0)] + [
        (m * (d - m) / ((m + 1) * (d - 1)), -m * d / ((m + 1) * (d - 1)))
        for m in range(1, d)
    ])


def ppt_positions(d):
    return np.array(((1, 0), (-1 / d, 1), (1 - 1 / d, -1)))


def bell_positions():
    return np.array(((1, 0), (0, 1), (1, -1)))


def trace_distance(s, a, z, b):
    root = np.sqrt(s.clip(0))
    difference = z * np.outer(root, root) + np.diag(a * s - b)
    return np.linalg.eigvalsh(difference).clip(0).sum()


def validate_measurement():
    rng = np.random.default_rng(71963)
    worst = 0
    for d in range(2, 13):
        for _ in range(26):
            p, f = rng.uniform(-1., 1., size=2)
            b = p / (d - 1)
            z = (d * f - p) / (d - 1)
            a = d * b - z
            exact = np.abs(positions(d) @ (p, f)).max()
            ppt = linprog(
                (-f, f - p, p),
                A_ub=((1, -1, -d), (-1, 1, -d), (1, -1, d), (-1, 1, d)),
                b_ub=(0, 0, d, d), bounds=[(0, 1)] * 3, method="highs"
            ).fun
            ppt_exact = max(abs(p), abs(f - p / d), abs(f - (1 - 1 / d) * p))
            assert abs(-ppt - ppt_exact) < 1e-10
            assert exact <= ppt_exact + 1e-12

            guesses = [rng.dirichlet(np.ones(d)) for _ in range(36)]
            guesses += [rng.dirichlet(np.full(d, 0.15)) for _ in range(36)]
            values = [trace_distance(s, a, z, b) for s in guesses]
            assert max(values) <= exact + 1e-12
            uniform_support = [np.r_[np.ones(r) / r, np.zeros(d - r)] for r in range(1, d + 1)]
            plateau = max(trace_distance(s, a, z, b) for s in uniform_support)
            assert abs(plateau - exact) < 1e-12

            for index in np.argsort(values)[-2:]:
                result = minimize(
                    lambda s: -trace_distance(s, a, z, b), guesses[index],
                    method="SLSQP", bounds=[(0.0, 1.0)] * d,
                    constraints=[{"type": "eq", "fun": lambda s: s.sum() - 1.0}],
                    options={"maxiter": 120, "ftol": 2e-11},
                )
                if abs(result.x.sum() - 1) > 1e-6:
                    continue
                value = trace_distance(result.x / result.x.sum(), a, z, b)
                worst = max(worst, value - exact)
                assert value <= exact + 3e-10, (d, p, f, value, exact)
    print(
        "286 PPT linear programs, 20,592 random probes, and 572 local optimizations checked; "
        f"largest excess {worst:.2g}"
    )


def occupations(total, d, minimum=1):
    if d == 1:
        if total >= minimum:
            yield (total,)
        return
    for first in range(minimum, total // d + 1):
        for tail in occupations(total - first, d - 1, first):
            yield (first,) + tail


@lru_cache
def occupation_blocks(d, k):
    counts = np.array(tuple(occupations(k + d - 1, d)), dtype=float)
    diagonal = np.eye(d)[None, :, :] * counts[:, None, :]
    roots = np.sqrt(counts)
    return diagonal, roots[:, None, :] * roots[:, :, None] / d


def support(d, k, direction):
    """Find a support point by all occupation matrices."""
    diagonal, bell = occupation_blocks(d, k)
    values, vectors = np.linalg.eigh(direction[0] * diagonal + direction[1] * bell)
    index = np.argmax(values[:, -1])
    value = values[index, -1] / k
    if value <= 0:
        return np.zeros(2), 0.
    vector = vectors[index, :, -1]
    point = np.array([vector @ diagonal[index] @ vector, vector @ bell[index] @ vector]) / k
    return point, value


def distance(d, k, x, probes, tolerance=6e-9):
    """Certify the optimal repair by primal and dual LP with column generation."""
    rows = np.r_[probes, -probes]
    points = [np.zeros(2)]
    for row in rows:
        point, _ = support(d, k, row)
        points.append(point)
    for _ in range(160):
        points_array = np.array(points)
        constraints = np.column_stack((-rows @ points_array.T, -np.ones(len(rows))))
        lp = linprog(
            np.r_[np.zeros(len(points)), 1.0], A_ub=constraints, b_ub=-rows @ x,
            A_eq=np.r_[np.ones(len(points)), 0.0][None, :], b_eq=[1.0],
            bounds=(0, None), method="highs",
            options={"dual_feasibility_tolerance": 1e-10, "primal_feasibility_tolerance": 1e-10},
        )
        assert lp.success, lp.message
        direction = -lp.ineqlin.marginals @ rows
        point, value = support(d, k, direction)
        lower = direction @ x - value
        if lp.fun - lower <= tolerance:
            repair = lp.x[:-1] @ points_array
            return float(lower), float(lp.fun), repair
        points.append(point)
    raise RuntimeError(f"Support certification did not converge for {d=}, {k=}, {x=}: {lp.fun - lower}")


def validate_distance():
    rng = np.random.default_rng(117928)
    worst_bracket = 0.
    changed = 0
    for d in range(2, 8):
        for k in range(2, 6):
            for _ in range(10):
                p = rng.random()
                x = np.array([p, p * rng.random()])
                local = distance(d, k, x, positions(d))
                ppt = distance(d, k, x, ppt_positions(d))
                bell = distance(d, k, x, bell_positions())
                bracket = max(upper - lower for lower, upper, _ in (local, ppt, bell))
                worst_bracket = max(worst_bracket, bracket)
                assert local[0] < ppt[1] + 1e-8 and ppt[0] < bell[1] + 1e-8
                changed += np.linalg.norm(local[2] - bell[2]) > 1e-6
    print(
        "240 three-metric repair comparisons checked; "
        f"largest bracket {worst_bracket:.2g}; {changed} changed repairs"
    )


def eb_distance(d, x, probes):
    """Solve the exact geometric LP over the EB polygon's half-spaces."""
    rows = np.r_[probes, -probes]
    support_constraints = np.c_[-rows, -np.ones(len(rows))]
    eb_constraints = np.array(((-1, 1, 0), (0, 1, 0), (2 / d, -1, 0)))
    lp = linprog(
        (0, 0, 1), A_ub=np.r_[support_constraints, eb_constraints],
        b_ub=np.r_[-rows @ x, (0, 1 / d, 1 / d)],
        bounds=((0, 1), (0, 1), (0, None)), method="highs",
    )
    assert lp.success
    return lp.fun


def validate_eb_distance():
    rng = np.random.default_rng(87913)
    for d in range(2, 18):
        for p, fraction in np.r_[[(1, 0), (1, 1)], rng.uniform(size=(58, 2))]:
            f = fraction * p
            upper = max(0., f - 1 / d)
            lower = max(0., (2 * p - 1) / d - f)
            plus = d / (d + 1)
            minus = d * (d - 2) / (d - 1) ** 2 if d > 2 else plus
            one_way = eb_distance(d, (p, f), positions(d))
            separable = eb_distance(d, (p, f), ppt_positions(d))
            bell = eb_distance(d, (p, f), bell_positions())
            assert abs(one_way - plus * upper - minus * lower) < 1e-10
            assert abs(separable - plus * upper - (1 if d > 2 else plus) * lower) < 1e-10
            assert abs(bell - upper - lower) < 1e-10
    print("960 three-metric entanglement-breaking closed forms verified by geometric LP")


def validate_sharp_examples():
    x = np.array((20 / 21, 4 / 7))
    repair = np.array((19 / 21, 32 / 63))
    for probes, exact in ((positions(3), 1 / 21), (bell_positions(), 59 / 1029)):
        lower, upper, _ = distance(3, 3, x, probes)
        assert lower - 1e-10 <= exact <= upper + 1e-10
    assert abs(np.max(abs(positions(3) @ (x - repair))) - 1 / 21) < 1e-15

    score = np.array((-1 / 3, 1.))
    gap = support(3, 4, score)[1] - support(3, 5, score)[1]
    assert abs(gap - (4 - sqrt(13)) / 15) < 1e-14 and gap > 1 / 40

    x = np.array((1., 0.))
    repair = np.array((3 / 4, 1 / 6))
    assert abs(eb_distance(3, x, positions(3)) - 1 / 4) < 1e-15
    assert abs(eb_distance(3, x, ppt_positions(3)) - 1 / 3) < 1e-15
    assert abs(np.max(abs(positions(3) @ (x - repair))) - 1 / 4) < 1e-15

    for d in range(2, 65):
        v = min(m + (d - 1) / m for m in range(1, d))
        p = (d - 1) / (20 * d)
        z = -v / (20 * d)
        f = (p + (d - 1) * z) / d
        assert 0 < 1 / 5 + f < 1 / 2 + p < 1
        local = np.max(abs(positions(d) @ (p, f)))
        ppt = np.max(abs(ppt_positions(d) @ (p, f)))
        bell = np.max(abs(bell_positions() @ (p, f)))
        assert abs(ppt / local - (d - 2 + v) / d) < 1e-14
        assert abs(bell / local - (d - 1 + v) / d) < 1e-14
    print("Two exact qutrit repairs, a finite hierarchy gap, and sharp norm ratios for 63 dimensions verified")


def validate_d4_examples():
    d, k = 4, 3
    x = np.array((1., 0.))
    probes = positions(d)
    full = (22 - 4 * sqrt(15)) / 61
    reduced = (2 - sqrt(2)) / 6
    for allowed, exact in ((probes, full), (probes[[0, -1]], reduced)):
        lower, upper, _ = distance(d, k, x, allowed)
        assert lower <= exact <= upper

    x = np.array((3 / 4, 0.))
    y = np.array((3 / 8, 9 / 32))
    assert abs(np.max(abs(probes @ (x - y))) - 5 / 12) < 1e-15
    assert abs(np.max(abs(probes[[0, -1]] @ (x - y))) - 3 / 8) < 1e-15
    assert abs(np.max(abs(ppt_positions(d) @ (x - y))) - 9 / 16) < 1e-15
    assert abs(np.max(abs(bell_positions() @ (x - y))) - 21 / 32) < 1e-15

    for d in range(2, 10):
        for k in range(2, 11):
            root = (sqrt((k + d - 3) ** 2 + 4 * k * (d - 1)) - (k + d - 3)) / 2
            assert abs(support(d, k, (2., -d))[1] - (1 + root / k)) < 1e-12
    d = 4
    for crossover, loss in ((14, 1.), (34, 9 / 8)):
        for k in range(crossover - 1, crossover + 2):
            negative = (support(d, k, (2., -d))[1] - 1) / (d * loss)
            positive = (support(d, k, (0., 1.))[1] - 1 / d) * d / (d + 1)
            assert (negative > positive) == (k >= crossover)
    print("Qudit intermediate setting and 78 signed occupation checks verify both hierarchy crossovers")


if __name__ == "__main__":
    validate_measurement()
    validate_distance()
    validate_eb_distance()
    validate_sharp_examples()
    validate_d4_examples()
