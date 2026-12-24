# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent finite checks. No network or external modules."""
from itertools import accumulate, combinations, combinations_with_replacement, product
import json
from cycles import summary, reports, capacity, search, shortest, envelope, analysis
from pathlib import Path


def checks():
    # Every ordered duration and idle vector (including trailing idle) at fixed span.
    cells = {}
    count = 0
    for n in range(1, 5):
        for span in range(max(n, 5), 12):
            for positions in combinations(range(span+n-1), 2*n-1):
                marks = (-1, *positions, span+n-1)
                amounts = [v-u-1 for u, v in zip(marks, marks[1:])]
                durations = [1+a for a in amounts[::2]]
                idle = amounts[1::2]
                lengths = [x+y for x, y in zip(durations, idle)]
                assert sum(lengths) == span
                starts = list(accumulate(lengths[:-1], initial=0))
                for cuts in ([], [2], [1, 3, 5]):
                    r = summary(durations, span, cuts)
                    key = json.dumps(r)
                    if key not in cells:
                        cells[key] = [[span+1]*(n+1), [-1]*(n+1)]
                    lo, hi = cells[key]
                    for k, v in enumerate(accumulate(sorted(lengths), initial=0)):
                        lo[k], hi[k] = min(lo[k], v), max(hi[k], v)
                        assert shortest(starts, span, k)[1] == v
                count += 1
    for key, bounds in cells.items():
        assert envelope(json.loads(key)) == bounds
    # Test the batch strategy by reconstructing all feasible totals on a short grid.
    trials = 0
    for n in range(2, 10):
        for q, rounds in product(range(1, 5), repeat=2):
            P = capacity(q, rounds)
            if P < n:
                continue
            groups = {}
            for x in combinations_with_replacement(range(5), n-1):
                def ask(batch):
                    return [x[i-1] for i in batch]
                queries, width = search(n, q, rounds, 4, ask)
                assert len(queries) <= rounds and sum(map(len, queries)) <= q
                assert width*P <= 4*(P-1-(q+rounds-1)//rounds)
                transcript = tuple((i, x[i-1]) for a in queries for i in a)
                t = (0, *x, 4)
                value = sum(b-a for a, b in zip(t[::2], t[1::2]))
                groups.setdefault(transcript, (width, []))[1].append(value)
                trials += 1
            for w, values in groups.values():
                assert max(values)-min(values) == w
    data = {k: analysis(r) for k, r in reports().items()}
    assert data == json.loads(Path(__file__).with_name('results.json').read_text())
    return dict(cycles=count, summaries=len(cells), schedules=trials)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    print(json.dumps(checks(), indent=2))
