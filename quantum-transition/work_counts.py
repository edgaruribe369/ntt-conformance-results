# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Count solver work on the original 216 workloads. No timings are profiled."""
import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import adaptive
import fast_cost
from benchmark import workloads
from reserve import choose, coarse, summary


def reference_widths(jobs):
    # Mirror only the reachable suffix states in the reference recurrence.
    incoming = Counter()
    for blocks, limit, _ in jobs:
        states = {0}
        for block in blocks:
            incoming[len(states)] += 1
            new = set()
            for z, p, s, m in (coarse(block), summary(block)):
                if m <= limit:
                    new.update(max(s, g+z) for g in states if g+p <= limit)
            states = new
    return dict(sorted(incoming.items()))


def tree_calls(jobs):
    # Function-entry counts include all recursive visits. No timing is recorded.
    targets = {getattr(fast_cost._Tree, name).__code__: name
               for name in ('__init__', '_credit', '_push', 'prefix', 'update')}
    counts = Counter()

    def count(frame, event, arg):
        if event == 'call':
            name = targets.get(frame.f_code)
            if name is not None:
                counts[name] += 1

    previous = sys.getprofile()
    sys.setprofile(count)
    try:
        for job in jobs:
            fast_cost.choose_fast(*job)
    finally:
        sys.setprofile(previous)
    return dict(sorted(counts.items()))


def counts(raw):
    _, jobs, _ = next(workloads(raw))
    trace = []
    for job in jobs:
        result = adaptive._plan(*job, adaptive.WIDTH_LIMIT, trace)
        if result[0] != choose(*job)[0]:
            raise ValueError('minimum reporting costs differ')
    visits = tree_calls(jobs)
    suffix = reference_widths(jobs)
    return dict(
        workloads=len(jobs), blocks=sum(len(parts) for parts, _, _ in jobs),
        samples=sum(len(block) for parts, _, _ in jobs for block in parts),
        reference_incoming_suffix_widths=suffix,
        reference_candidate_tests=2*sum(w*n for w, n in suffix.items()),
        tree_calls_including_recursion=visits,
        adaptive_outgoing_widths=dict(sorted(Counter(trace).items())),
        fallback_count=sum(w > adaptive.WIDTH_LIMIT for w in trace))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv', type=Path, required=True)
    print(json.dumps(counts(parser.parse_args().csv.read_bytes()), indent=2))
