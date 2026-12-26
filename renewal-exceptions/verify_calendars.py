"""Independent direct assignment MILP and EDF check for the archived calendars.

Example: python3 verify_calendars.py ../renewal-exceptions
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe

import calendar
from collections import Counter
import csv
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import random
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


def arrivals(expiries, seed):
    generator = random.Random(seed)
    jobs = []
    for seconds in expiries:
        jitter = generator.randint(0, 259200)
        start = -(-(seconds + jitter) // 3600)
        end = seconds // 3600 + 96
        jobs.append((start, end))
    return sorted(jobs)


def scenarios(jobs, period, width):
    slots = tuple(range(period - 1, max(d for _, d in jobs), period))
    incidents = []
    for start in range(0, jobs[-1][0] + 1, 12):
        affected = [i for i, (r, _) in enumerate(jobs) if 0 <= r - start < width]
        if affected:
            incidents.append(affected)
    return incidents, slots


def replay(jobs, delay, incidents, slots, plan):
    for case in incidents:
        pending = set(case)
        for hour in slots:
            available = [i for i in pending if jobs[i][0] + (0 if i in plan else delay) <= hour]
            if available:
                first_due = min(available, key=lambda i: (jobs[i][1], i))
                if hour >= jobs[first_due][1]:
                    return False
                pending.remove(first_due)
        if pending:
            return False
    return True


def exact(jobs, delay, incidents, slots):
    """One binary enrollment per job plus binary incident/job/hour assignments.

    Every affected job gets one slot per scenario. A job can use an early
    slot only when it is enrolled. Each supply unit can be assigned once
    in its scenario. No covering quotas or interval simplifications are used.
    """
    n = len(jobs)
    nvars = n
    values, row, col, lo, hi = [], [], [], [], []

    def add(variables, lower, upper, minus=None):
        for var in variables:
            row.append(len(lo))
            col.append(var)
            values.append(1)
        if minus is not None:
            row.append(len(lo))
            col.append(minus)
            values.append(-1)
        lo.append(lower)
        hi.append(upper)

    for case in incidents:
        by_slot = {t: [] for t in slots}
        for i in case:
            release, deadline = jobs[i]
            positions, early = [], []
            for t in slots:
                if release <= t < deadline:
                    by_slot[t].append(nvars)
                    positions.append(nvars)
                    if t - release < delay:
                        early.append(nvars)
                    nvars += 1
            add(positions, 1, 1)
            if early:
                add(early, -np.inf, 0, minus=i)
        for candidates in by_slot.values():
            if len(candidates) > 1:
                add(candidates, 0, 1)

    matrix = coo_matrix((values, (row, col)), shape=(len(lo), nvars)).tocsc()
    cost = np.zeros(nvars)
    cost[:n] = 1
    result = milp(cost, integrality=np.ones(nvars), bounds=Bounds(0, 1),
                  constraints=LinearConstraint(matrix, lo, hi), options={"mip_rel_gap": 0.0})
    if result.status == 2:
        return None
    if not result.success or abs(result.fun - round(result.fun)) > 1e-6:
        raise RuntimeError(result.message)
    chosen = {i for i, x in enumerate(result.x[:n]) if x > 0.5}
    assert len(chosen) == round(result.fun)
    assert replay(jobs, delay, incidents, slots, chosen)
    return len(chosen)


def check(folder):
    data = folder / "validity.csv"
    assert sha256(data.read_bytes()).hexdigest() == "4104717ef1be7486fafefe991d1d7d66eb72b3c5b2bb8d83f3f58eec1adab801"
    midnight = calendar.timegm((2026, 8, 18, 0, 0, 0))
    with data.open() as stream:
        offsets = [int(r["not_after"]) - midnight for r in csv.DictReader(stream)]
    expiries = [t for t in offsets if 0 <= t < 86400]
    assert len(expiries) == 22
    rows = json.loads((folder / "results.json").read_text())
    grid = product(range(50), range(24, 61, 12), (4, 6, 8), (36, 60))
    summary = Counter()
    errors = Counter()
    for row, (seed, delay, period, width) in zip(rows, grid, strict=True):
        assert (row["seed"], row["delay"], row["period"], row["width"]) == (seed, delay, period, width)
        jobs = arrivals(expiries, seed)
        cases, slots = scenarios(jobs, period, width)
        assert sum(d > f for (_, d), (_, f) in combinations(jobs, 2)) == row["inversions"]
        optimum = exact(jobs, delay, cases, slots)
        summary["solved"] += 1
        if "overload" in row:
            case, start, stop, confined, room = row["overload"]
            assert sum(jobs[i][0] >= start and jobs[i][1] <= stop for i in cases[case]) == confined
            assert sum(start <= t < stop for t in slots) == room < confined
            assert optimum is None and not replay(jobs, delay, cases, slots, set(range(22)))
            summary["infeasible"] += 1
            continue
        assert optimum is not None
        assert row["optimum"] == optimum == len(set(row["best"]))
        assert replay(jobs, delay, cases, slots, set(row["best"]))
        plan = set(row["plan"])
        assert len(plan) == len(row["plan"]) == row["upper"]
        assert plan <= set(range(22)) and replay(jobs, delay, cases, slots, plan)
        assert row["lower"] <= optimum <= row["upper"], (row, optimum)
        assert row["upper"] - row["lower"] <= row["exceptions"] - row["threshold"]
        if row["nested"]:
            assert row["lower"] == row["upper"]
        summary["feasible"] += 1
        summary["feasible_scenarios"] += len(cases)
        summary["tight_lower"] += row["lower"] == optimum
        summary["optimal_plan"] += row["upper"] == optimum
        summary["closed"] += row["upper"] == row["lower"]
        summary["optimum_total"] += optimum
        summary["plan_total"] += row["upper"]
        errors[optimum - row["lower"], row["upper"] - optimum] += 1
    print(json.dumps(summary, sort_keys=True, indent=2))
    print("Lower slack, upper excess, number of cases")
    for (low, high), number in sorted(errors.items()):
        print(low, high, number)


if __name__ == "__main__":
    check(Path(sys.argv[1]))
