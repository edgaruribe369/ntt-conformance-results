# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Controlled scan ablation on the 216 original planning jobs."""
import argparse
import json
import platform
from pathlib import Path
from statistics import median

from adaptive import choose_adaptive
from benchmark import measure, validate, workloads
from fast_cost import choose_fast
from reserve import choose


def both(part):
    """Compute the ordered and coarse summaries together in one linear scan."""
    z = p = low = m = u = 0
    for value in part:
        z += value
        if value > 0:
            u += value
            if z > p:
                p = z
            if z - low > m:
                m = z - low
        elif z < low:
            low = z
    return (z, u, u, u), (z, p, z-low, m)


def choose_fused(parts, budget, prices=None):
    """Reference recurrence and links, with the two summary scans replaced by both()."""
    if budget < 0:
        return None
    if prices is None:
        prices = [1]*len(parts)
    if len(parts) != len(prices) or any(k < 0 for k in prices):
        raise ValueError('one nonnegative price per block required')
    costs = {0:0}
    parents = []
    for j, (part, price) in enumerate(zip(parts,prices),1):
        nxt = {}
        link = {}
        for mode, (z,p,s,m) in enumerate(both(part)):
            for g,cost in costs.items():
                if max(m, g+p) > budget:
                    continue
                h = max(s, g+z)
                new = cost + mode*price
                if h not in nxt or new < nxt[h]:
                    nxt[h] = new
                    link[h] = (g,mode)
        if not nxt:
            return None
        costs = nxt
        parents.append(link)
    end = min(costs, key=costs.get)
    cost = costs[end]
    selected = []
    for j in range(len(parts),0,-1):
        end, mode = parents[j-1][end]
        if mode:
            selected.append(j)
    return cost, selected[::-1]


def run(raw):
    _, jobs, loops = next(workloads(raw))
    solvers = [choose, choose_fast, choose_fused, choose_adaptive]
    reference = validate(choose, jobs)
    for method in solvers:
        if validate(method, jobs) != reference:
            raise ValueError('candidate costs differ')
    samples = {method.__name__: [] for method in solvers}
    repetitions = 16
    for iteration in range(repetitions):
        # Each solver runs equally often in each position.
        offset = iteration % len(solvers)
        for method in solvers[offset:] + solvers[:offset]:
            samples[method.__name__].append(round(measure(method, jobs, loops), 6))
    return dict(runtime=[platform.python_implementation(), platform.python_version(),
                         platform.system(), platform.machine()],
                workloads=len(jobs), batch_loops=loops, repetitions=repetitions,
                order='Cyclic rotation by one position per repetition',
                metric='Wall milliseconds per batch of 216 plan-producing calls',
                median_ms={name:round(median(s),6) for name,s in samples.items()},
                samples_ms=samples)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv', type=Path, required=True)
    print(json.dumps(run(parser.parse_args().csv.read_bytes()), indent=2))
