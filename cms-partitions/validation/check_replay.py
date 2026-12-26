"""Independent replay check using every possible last-group size.

Run from the project root. The optimization does not assume balanced groups.
For a total of n participants the final group can contain s = 1,...,n.
The remaining n - s participants have the same unrestricted problem. Tuple
ordering selects minimum cost and then minimum count, including in ties.
"""
# SPDX-License-Identifier: MIT
from collections import defaultdict
from csv import DictReader
from itertools import product
from pathlib import Path


PAYLOADS = (256, 1024, 4096, 16384, 65536, 1048576)
PRICES = (1, 4, 16)
INPUTS = {"enron": (10454, 16029, 36), "eu": (209508, 327336, 39)}


def wrapped(size):
    """Total DER size using an explicit loop for the long-form octets."""
    length = 1
    if size >= 128:
        remaining = size
        while remaining:
            length += 1
            remaining //= 256
    return 1 + length + size


def sizes(payload, width, limit):
    content = wrapped(11 + 32 + wrapped(payload))
    lengths = [0]
    for count in range(1, limit + 1):
        recipients = wrapped(count * width)
        body = wrapped(3 + recipients + content + 18)
        lengths.append(wrapped(13 + wrapped(body)))
    return lengths


def optimize(lengths, price):
    opt = [(0, 0)]
    for n in range(1, len(lengths)):
        opt.append(min((opt[n-s][0] + (s + price) * lengths[s], opt[n-s][1] + 1)
                       for s in range(1, n + 1)))
    return opt


def partition(n, count):
    return [(n + j) // count for j in range(count)]


def outcomes(histogram, payload, price):
    limit = max(histogram)
    old = sizes(payload, 475, limit)
    new = sizes(payload, 1224, limit)
    affine = [payload + 101 + 1224 * n for n in range(limit + 1)]
    choices = {"inherited": old, "retuned": new, "affine": affine}
    best = {k: optimize(lengths, price) for k, lengths in choices.items()}
    totals = defaultdict(lambda: [0, 0, 0, 0])
    for n, frequency in histogram.items():
        endpoint = min(((n + price) * new[n], 1), (n * (1 + price) * new[1], n))
        plans = {"one": 1, "individual": n, "endpoints": endpoint[1]}
        for label, lengths in choices.items():
            cost, count = best[label][n]
            value = sum((s + price) * lengths[s] for s in partition(n, count))
            if value != cost:
                raise ValueError(("balance gap", label, payload, price, n, value, cost))
            plans[label] = count
        for label, count in plans.items():
            accumulated = totals[label]
            for s in partition(n, count):
                accumulated[0] += frequency * new[s]
                accumulated[1] += frequency * s * new[s]
                accumulated[2] += frequency * s * (s - 1)
                accumulated[3] += frequency
    return totals


def check():
    expected = {}
    for name, summary in INPUTS.items():
        with (Path("inputs") / (name + ".csv")).open(newline="") as f:
            histogram = {}
            for row in DictReader(f):
                n, events = int(row["recipients"]), int(row["events"])
                if n < 1 or events < 1 or n in histogram:
                    raise ValueError(("bad histogram", name))
                histogram[n] = events
        facts = (sum(histogram.values()), sum(n * v for n, v in histogram.items()),
                 max(histogram))
        if facts != summary:
            raise ValueError(("unexpected totals", name, facts))
        for p, a in product(PAYLOADS, PRICES):
            for label, values in outcomes(histogram, p, a).items():
                expected[name, p, a, label] = values
    count = len(expected)
    with open("replay.csv", newline="") as f:
        for row in DictReader(f):
            key = row["source"], int(row["p"]), int(row["a"]), row["policy"]
            observed = [int(row[k]) for k in ("up", "down", "other", "copies")]
            predicted = expected.pop(key, None)
            if predicted != observed:
                raise ValueError(("unexpected replay entry", key, observed, predicted))
    if expected:
        raise ValueError(("missing entries", list(expected)[:2]))
    print(count, "aggregate replay rows matched unrestricted partition checks")


if __name__ == "__main__":
    check()
