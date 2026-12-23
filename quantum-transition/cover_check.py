# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Offline cross-check via unit-cost vertex covers. Intended for the 54 small cases."""

import argparse
import csv
import hashlib
import io
import json
from itertools import accumulate, combinations, product
from pathlib import Path

SHA256_LF = 'f512eab1d7cac384c03cb29492061f2c40a942d8f1c7151299c07ea60a7b7b84'


def read_supply(path):
    raw = path.read_bytes().replace(b'\r\n', b'\n')
    if hashlib.sha256(raw).hexdigest() != SHA256_LF:
        raise ValueError('expected the published v2 baseline CSV')
    rows = list(csv.DictReader(io.StringIO(raw.decode('ascii'))))
    supply = {db: [int(row['SecureKeyRate_bps']) // 256 for row in rows
                   if row['VOA_dB'] == f'{db}.0'] for db in (9, 12, 15)}
    if len(rows) != 315 or any(len(group) != 105 for group in supply.values()):
        raise ValueError('unexpected number of readings')
    return supply


def largest_segment(values):
    # Directly compare every pair of cumulative totals, including empty segments.
    totals = list(accumulate(values, initial=0))
    return max(b - a for i, a in enumerate(totals) for b in totals[i:])


def crossing_segments(blocks):
    """Enumerate both endpoint modes for each pair of distinct boundary blocks."""
    coarse = [sum(v for v in b if v > 0) for b in blocks]
    prefixes = [(u, max(sum(b[:j]) for j in range(len(b) + 1)))
                for u, b in zip(coarse, blocks)]
    suffixes = [(u, max(sum(b[j:]) for j in range(len(b) + 1)))
                for u, b in zip(coarse, blocks)]
    cut = list(accumulate(map(sum, blocks), initial=0))
    crossings = []
    for i, j in combinations(range(len(blocks)), 2):
        middle = cut[j] - cut[i + 1]
        for left, right in product((0, 1), repeat=2):
            value = suffixes[i][left] + middle + prefixes[j][right]
            # A violation forces detail on at least one endpoint still coarse.
            endpoints = {k for k, mode in ((i, left), (j, right)) if not mode}
            crossings.append((value, endpoints))
    return coarse, crossings


def minimum_count(coarse, crossings, limit, witness=None):
    """Assume the all-detailed sequence passes. Enumerate covers by cardinality."""
    forced = {i for i, u in enumerate(coarse) if u > limit}
    edges = []
    for value, endpoints in crossings:
        if value <= limit:
            continue
        if not endpoints:
            raise ValueError('infeasible even with full detail')
        if len(endpoints) == 1:
            forced.update(endpoints)
        else:
            edges.append(endpoints)
    edges = [e for e in edges if e.isdisjoint(forced)]
    if witness is not None:
        chosen = {i - 1 for i in witness}
        if (len(chosen) != len(witness) or not forced <= chosen
                or not chosen <= set(range(len(coarse)))
                or any(e.isdisjoint(chosen) for e in edges)):
            raise ValueError('reported block selection does not cover violations')
    free = sorted(set().union(*edges))
    for size in range(len(free) + 1):
        for subset in combinations(free, size):
            if all(not e.isdisjoint(subset) for e in edges):
                return len(forced) + size
    raise ValueError('no cover')


def verify(path):
    data = read_supply(path)
    reference = json.loads(Path(__file__).with_name('results.json').read_text())
    scenarios = reference['scenarios']
    expected = {(r['attenuation_db'], r['percent'], r['width']): r for r in scenarios}
    if len(expected) != 54 or len(scenarios) != 54:
        raise ValueError('expected 54 distinct scenarios')
    rows = []
    for db, load, width in product(data, (90, 95, 99), (5, 7, 15, 21, 35, 105)):
        supply = data[db]
        demand = load * sum(supply) // (100 * len(supply))
        x = [demand - v for v in supply]
        blocks = [x[i:i + width] for i in range(0, len(x), width)]
        ordered = largest_segment(x)
        coarse, crossings = crossing_segments(blocks)
        worst = max(coarse + [v for v, endpoints in crossings if len(endpoints) == 2])
        record = expected[db, load, width]
        count = minimum_count(coarse, crossings, ordered, record['exact_blocks'])
        relaxed = minimum_count(coarse, crossings, ordered * 11 // 10)
        fields = ('demand', 'ordered', 'unordered', 'count', 'count_at_110pct')
        if ([demand, ordered, worst, count, relaxed] != [record[f] for f in fields]
                or len(record['exact_blocks']) != count):
            raise ValueError(f'disagreement at {(db, load, width)}')
        rows.append([db, load, width, count, relaxed])
    return {'scenarios': len(rows), 'optima_checked': 2 * len(rows),
            'columns': ['attenuation_db', 'percent', 'width', 'count', 'count_at_110pct'],
            'rows': rows}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv', type=Path, required=True)
    print(json.dumps(verify(parser.parse_args().csv), indent=2))
