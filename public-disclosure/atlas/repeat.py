# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Run python3 repeat.py > repeat-results.json with the standard library.

Reuse one fixed hidden x in q states for r releases with fresh independent
coins. In each release choose uniformly from the short label (x,0) and the
q-1 long labels (j,2), j != x. For the three-bit cube this renames ONLY
the long center j to j XOR 7. It preserves the observed information.

Each supported string has probability 1/n where n=q**r. Let k(w) count
compatible inputs. Against an output-only simulator Q the mean overlap over
x equals sum_w k(w)*min(1/n,Q(w))/q. It is maximized by filling n atoms
of highest k up to 1/n each. All long-only strings missing some label have
k >= 1. The L long-only strings covering all q labels have k = 0. Strings
with a short symbol have k <= 1. Thus keep every feasible long-only atom
and spread the remaining L/n uniformly over compatible short-containing
strings. Each x allows h=n-(q-1)**r such strings, and they are disjoint
across x. Each has capacity 1/n and L <= h by counting long-only strings
containing one specified label. This Q gives every x equal overlap
((q-1)**r + L/q)/n, so the mean bound is tight for worst-case TV.

The uniform redistribution above uses r. A second, causal simulator draws
independent uniform labels. When all q first appear, it locks the last new
label and marks that label short from then on, including its first draw.
The prefix before locking excludes the locked label. Dropping all tier
marks recovers the original draws. Hence this map retains all feasible
long-only strings and replaces L impossible strings with L distinct
compatible strings of multiplicity one. By symmetry L/q of the latter
belong to each x. This one process attains the optimum at every fixed r.
Only metadata is modeled. No assertion for adaptive stopping times.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from math import comb


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def formula(q, r):
    if q < 2 or r < 1:
        raise ValueError("Need q >= 2 and r >= 1")
    n = q**r
    short = n - (q - 1)**r
    # Inclusion-exclusion counts the onto maps from r positions to q labels.
    onto = sum((-1)**i * comb(q, i) * (q - i)**r for i in range(q + 1))
    require(0 <= onto <= short and (onto > 0) == (r >= q), "onto count")
    product_tv = F(short, n)
    minimax_tv = product_tv - F(onto, q * n)
    require(0 <= minimax_tv <= F(q - 1, q), "radius")
    return onto, product_tv, minimax_tv


def causal(q, draws):
    """Online process. Does not need the horizon or any hidden x."""
    seen = set()
    locked = None
    for j in draws:
        if locked is None:
            seen.add(j)
            if len(seen) == q:
                locked = j
        yield j, (0 if j == locked else 2)


def exhaustive(q, r):
    """Enumerate (2q)^r words and optimize average overlap by direct ranking."""
    labels = list(product(range(q), (0, 2)))
    rows = []
    for x in range(q):
        choices = [(x, 0)] + [(j, 2) for j in range(q) if j != x]
        rows.append(set(product(choices, repeat=r)))
    words = list(product(labels, repeat=r))
    counts = Counter(w for row in rows for w in row)
    n = q**r
    require(all(len(row) == n for row in rows), "row support")
    best = sorted((counts[w] for w in words), reverse=True)[:n]
    lower = 1 - F(sum(best), q * n)
    long = {w for w in words if all(t == 2 for _, t in w)}
    possible = set(counts)
    unused = long - possible
    replace = possible - long
    require(all(counts[w] == 1 for w in replace), "unique short owner")
    original = {w: F(1, n) for w in long}
    improved = {w: F(1, n) for w in long & possible}
    improved.update(dict.fromkeys(replace, F(len(unused), n * len(replace))))
    onto, baseline, prediction = formula(q, r)
    require(len(unused) == onto and lower == prediction, "ranked optimum")
    online = {}
    for draws in product(range(q), repeat=r):
        transcript = tuple(causal(q, draws))
        require(tuple(j for j, _ in transcript) == draws, "injectivity")
        require(transcript[:-1] == tuple(causal(q, draws[:-1])), "prefix consistency")
        require(transcript in possible, "online simulator support")
        online[transcript] = F(1, n)
    for row in rows:
        require(len((set(online) - long) & row) * q == onto, "locked label balance")
    for law, expected in [(original, baseline), (improved, lower), (online, lower)]:
        require(sum(law.values()) == 1 and max(law.values()) <= F(1, n), "mass")
        for row in rows:
            # Direct L1 over the whole alphabet, independent of the overlap proof.
            tv = sum(abs(F(int(w in row), n) - law.get(w, 0)) for w in words) / 2
            require(tv == expected, "exact row distance")
    return [q, r, len(words), len(unused), str(baseline), str(lower)]


def main():
    checks = [exhaustive(q, r) for q in (2, 3, 4) for r in range(1, q + 2)]
    q = 8
    table = []
    # Independent recursion by number of distinct labels in long-only words.
    ways = [1] + [0] * q
    for r in range(1, 33):
        ways = [0] + [k * ways[k] + (q - k + 1) * ways[k - 1] for k in range(1, q + 1)]
        onto, baseline, radius = formula(q, r)
        require(ways[q] == onto and sum(ways) == q**r, "occupancy recursion")
        table.append([r, onto, str(baseline), str(radius)])
    print(json.dumps({
        "scope": "Fixed x and independent releases. Metadata only. Causal simulator optimal at every fixed horizon.",
        "online_prefix_checks": sum(q**r for q, r, *_ in checks),
        "online_and_block_optimum_matches": len(checks),
        "small_columns": ["q", "r", "enumerated_words", "onto", "product_tv", "minimax_tv"],
        "small": checks, "enumerated_words": sum(row[2] for row in checks),
        "q8_columns": ["r", "onto", "product_tv", "minimax_tv"],
        "q8": table
    }, separators=(",", ":")))


if __name__ == "__main__":
    main()
