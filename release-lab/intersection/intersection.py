# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact common-threshold transitions. No model inference or signing."""
from collections import Counter
import json
from pathlib import Path
from statistics import median
import sys

PAIRED = Path(__file__).resolve().parents[1]/"paired"
sys.path.insert(0, str(PAIRED))
import paired

M = paired.PPM
REPEATS = (1, 16, 256, 65536)


def three(cells):
    """Discard identities and pairings, retaining ONLY three empirical histograms."""
    paired.pair_metrics(cells, 0)  # Check the upstream cell contract first.
    x, y, z = Counter(), Counter(), Counter()
    for length, miss_x, miss_y, frequency in cells:
        a = (length-miss_x)*M//length
        b = (length-miss_y)*M//length
        x[a] += frequency
        y[b] += frequency
        z[min(a, b)] += frequency
    return x, y, z


def transitions(distributions, t):
    """A 2x2 table for a shared whole-ppm cutoff on trusted distributions."""
    paired.require(paired.integer(t, 0, M), "Invalid ppm threshold")
    x, y, z = distributions
    n = sum(x.values())
    if not n or n != sum(y.values()) or n != sum(z.values()):
        raise ValueError("Inconsistent totals")
    a, b, both = [sum(f for level, f in h.items() if level >= t) for h in (x, y, z)]
    result = dict(both_pass=both, newly_failing=a-both, recovered=b-both, both_fail=n-a-b+both)
    if min(result.values()) < 0:
        raise ValueError("Inconsistent overlap")
    return result


def verify_thresholds(cells, distributions):
    """Check one representative per constant interval against the full paired calculation."""
    jumps = {0}
    for n, a, b, _ in cells:
        for miss in (a, b):
            level = (n-miss)*M//n
            if level < M:
                jumps.add(level+1)
    by_level = sorted(jumps)
    coverage = 0
    for t, end in zip(by_level, by_level[1:]+[M+1], strict=True):
        ref = paired.pair_metrics(cells, t)
        actual = transitions(distributions, t)
        expected = dict(both_pass=ref["texts"]-ref["baseline_below"]-ref["newly_failing"],
                        newly_failing=ref["newly_failing"], recovered=ref["recovered"],
                        both_fail=ref["candidate_below"]-ref["newly_failing"])
        if actual != expected:
            raise ArithmeticError("Transition mismatch")
        coverage += end-t
    if coverage != M+1:
        raise ArithmeticError("Incomplete threshold coverage")
    return len(jumps)


def tables(cells, repeats=1):
    """Use exact miss counts on a known equal-length grid to label occupied levels."""
    x, y, z = three(cells)
    n = cells[0][0]
    if not (n <= 255 and all(row[0] == n for row in cells)
            and type(repeats) is int and repeats > 0):
        raise ValueError("Size fixture requires one length up to 255 and positive repetition")
    inverse = {(n-i)*M//n: i for i in range(n+1)}
    joint = sorted((a, b, f*repeats) for _, a, b, f in cells)
    triple = sorted((inverse[v], x[v]*repeats, y[v]*repeats, z[v]*repeats)
                    for v in set(x) | set(y))
    return joint, triple


def encode(rows, joint, bitpacked):
    """One fixed key width and one frequency width. Both sides know the roster."""
    keys = 2 if joint else 1
    counts = 1 if joint else 3
    total = sum(row[keys] for row in rows)
    if bitpacked:
        kw = max(1, max(max(row[:keys]) for row in rows).bit_length())
        fw = max(max(row[keys:]) for row in rows).bit_length()
        header = bytes([kw, fw])
    else:
        kw, fw = 8, 8*((total.bit_length()+7)//8)
        header = b""
    widths = [kw]*keys + [fw]*counts
    word = used = 0
    for row in rows:
        for value, width in zip(row, widths, strict=True):
            if not 0 <= value < (1 << width):
                raise ValueError("Field overflow")
            word = (word << width) | value
            used += width
    return header+word.to_bytes((used+7)//8, "big")


def decode(payload, total, joint, bitpacked):
    """Known totals delimit each table. Up to seven zero padding bits precede the body."""
    keys = 2 if joint else 1
    counts = 1 if joint else 3
    if bitpacked:
        kw, fw = payload[:2]
        payload = payload[2:]
    else:
        kw, fw = 8, 8*((total.bit_length()+7)//8)
    if not 1 <= kw <= 8 or not 1 <= fw <= 32 or not 1 <= total <= paired.LIMIT:
        raise ValueError("Invalid widths or roster")
    widths = [kw]*keys + [fw]*counts
    word, available = int.from_bytes(payload, "big"), 8*len(payload)
    frequencies, rows = [0]*counts, []
    while min(frequencies) < total:
        values = []
        for width in reversed(widths):
            if width > available:
                raise ValueError("Missing fields")
            values.append(word & ((1 << width)-1))
            word >>= width
            available -= width
        row = tuple(reversed(values))
        if not any(row[keys:]) or (rows and row[:keys] >= rows[-1][:keys]):
            raise ValueError("Non-canonical row")
        rows.append(row)
        frequencies = [x+y for x, y in zip(frequencies, row[keys:], strict=True)]
    if word or available >= 8 or frequencies != [total]*counts:
        raise ValueError("Inconsistent table length")
    return list(reversed(rows))


def sizes(cells, factor):
    joint, triple = tables(cells, factor)
    total = factor*sum(c[-1] for c in cells)
    result = {}
    for is_joint, rows, name in ((True, joint, "joint"), (False, triple, "three")):
        for bitpacked, mode in ((False, "sparse"), (True, "packed")):
            raw = encode(rows, is_joint, bitpacked)
            if decode(raw, total, is_joint, bitpacked) != rows:
                raise ArithmeticError("Size control failed round trip")
            result[name+"_"+mode] = len(raw)
    return result


def summary(rows):
    def arm(mode):
        a, b = ([r[key+"_"+mode] for r in rows] for key in ("joint", "three"))
        wins = sum(y < x for x, y in zip(a, b))
        ties = sum(y == x for x, y in zip(a, b))
        return dict(joint_bytes=sum(a), three_bytes=sum(b), median_joint=median(a),
                    median_three=median(b), smaller=wins, equal=ties, larger=len(rows)-wins-ties)
    return dict(sparse=arm("sparse"), packed=arm("packed"))


def run():
    doc = paired.read_profile(PAIRED/"profiles.json")
    paired.assess(doc)
    rows = []
    for i, pair in enumerate(doc["pairs"]):
        cells = pair["cells"]
        dist = three(cells)
        rows.append(dict(pair_index=i, cohort=pair["cohort"], examples=sum(dist[0].values()),
                         intervals=verify_thresholds(cells, dist),
                         at_99=transitions(dist, 990000), **sizes(cells, 1)))
    if len(rows) != 23:
        raise ValueError("The pinned study has 23 pairs")
    return dict(pairs=len(rows), texts=sum(r["examples"] for r in rows),
                intervals_tested=sum(r["intervals"] for r in rows),
                integer_cutoffs_covered=len(rows)*(M+1),
                by_cohort={g: summary([r for r in rows if r["cohort"] == g])
                           for g in sorted({r["cohort"] for r in rows})},
                multiplicity={str(k): summary([sizes(p["cells"], k) for p in doc["pairs"]])
                              for k in REPEATS}, rows=rows)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
