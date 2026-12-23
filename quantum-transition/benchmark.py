# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Compare both plan-producing algorithms. Run with --csv on the pinned QKD data."""
import argparse
import gc
import json
import platform
import statistics
import time
from pathlib import Path

from fast_cost import choose_fast
from reserve import SHA256_LF, URL, choose, read, reserve, summary

REPEATS = 12


def workloads(raw):
    empirical = []
    for rates in read(raw).values():
        supplied = [v // 256 for v in rates]
        for load in (90, 95, 99):
            demand = load * sum(supplied) // (100 * len(supplied))
            x = [demand - v for v in supplied]
            ordered = summary(x)[3]
            for width in (5, 7, 15, 21, 35, 105):
                blocks = [x[i:i + width] for i in range(0, len(x), width)]
                weights = [(3*i + 1) % 7 for i in range(len(blocks))]
                for limit in (ordered, 11*ordered//10):
                    for prices in (None, weights):
                        empirical.append((blocks, limit, prices))
    yield 'lab_rates_modeled_demand', empirical, 8
    # Distinct increasing suffix choices retain many suffix states in choose.
    for k, loops in ((128, 8), (256, 4), (512, 2), (1024, 1)):
        blocks = [[i, -i] for i in range(1, k + 1)]
        prices = [(3*i + 1) % 7 for i in range(k)]
        yield 'synthetic_' + str(k), [(blocks, 3*k//2, prices)], loops


def validate(method, jobs):
    costs = []
    for blocks, limit, prices in jobs:
        cost, selected = method(blocks, limit, prices)
        charged = len(selected) if prices is None else sum(prices[j-1] for j in selected)
        if (selected != sorted(set(selected)) or any(j < 1 or j > len(blocks) for j in selected)
                or cost != charged or reserve(blocks, selected) > limit):
            raise ValueError('invalid plan')
        costs.append(cost)
    return costs


def measure(method, jobs, loops):
    gc.collect()
    start = time.perf_counter_ns()
    for _ in range(loops):
        for blocks, limit, prices in jobs:
            method(blocks, limit, prices)
    return (time.perf_counter_ns() - start) / (loops * 1e6)


def run(raw):
    out = {
        'source': URL, 'sha256_lf': SHA256_LF,
        'runtime': [platform.python_implementation(), platform.python_version(),
                    platform.system(), platform.machine()],
        'metric': 'Wall milliseconds per complete workload. Both solvers return plans.',
        'clock': 'time.perf_counter_ns', 'gc_enabled': gc.isenabled(),
        'procedure': 'One validation pass per solver, then alternating first solver. '
                     'Input construction and plan validation are outside timed loops. '
                     'Full garbage collection precedes each timed batch.',
        'repetitions': REPEATS,
        'lab': '54 workload scenarios, two reserve limits and two price rules, '
               '1 to 21 blocks. Prices are unit or (3*j+1) mod 7 for zero-based j.',
        'synthetic': 'k blocks (i,-i) for i=1..k, limit floor(3*k/2), '
                     'prices (3*j+1) mod 7 for zero-based j.',
        'results': []
    }
    for label, jobs, loops in workloads(raw):
        costs = validate(choose, jobs)
        if costs != validate(choose_fast, jobs):
            raise ValueError('cost disagreement')
        samples = {'choose': [], 'choose_fast': []}
        for i in range(REPEATS):
            pair = (choose, choose_fast) if i % 2 == 0 else (choose_fast, choose)
            for method in pair:
                samples[method.__name__].append(round(measure(method, jobs, loops), 6))
        med = {name: statistics.median(values) for name, values in samples.items()}
        out['results'].append(dict(
            name=label, jobs=len(jobs), cost_sum=sum(costs), batch_loops=loops,
            median_ms={name: round(value, 6) for name, value in med.items()},
            reference_over_tree=round(med['choose']/med['choose_fast'], 4),
            samples_ms=samples))
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv', type=Path, required=True)
    print(json.dumps(run(parser.parse_args().csv.read_bytes()), indent=2))
