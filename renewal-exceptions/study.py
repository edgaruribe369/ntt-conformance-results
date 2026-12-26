"""Offline calendar stress exercise. Only the two validity dates per record are observed."""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
import csv
from datetime import datetime, timezone
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from random import Random

from reserve import certificate, Incident, Overload, project
from proof import pack, verify, finish

HERE = Path(__file__).resolve().parent
DAY = 86400
ORIGIN = int(datetime(2026, 8, 18, tzinfo=timezone.utc).timestamp())


def dates():
    path = HERE / "validity.csv"
    assert sha256(path.read_bytes()).hexdigest() == "4104717ef1be7486fafefe991d1d7d66eb72b3c5b2bb8d83f3f58eec1adab801"
    with path.open() as stream:
        return [(int(row["not_before"]), int(row["not_after"])) for row in csv.DictReader(stream)]


def inversion_count(data):
    return sum((a - b) * (c - d) < 0 for (a, c), (b, d) in combinations(data, 2))


def calendar(expiries, seed, delay, rate, width):
    rng = Random(seed)
    events = []
    for expiry in expiries:
        offset = rng.randrange(72 * 3600 + 1)
        # Model slot zero is 30 days before ORIGIN, the midnight of expiry day.
        release = (expiry - ORIGIN + offset + 3599) // 3600
        deadline = 96 + (expiry - ORIGIN) // 3600
        events.append((release, deadline))
    r, d = zip(*sorted(events))
    supply = tuple(int((t + 1) % rate == 0) for t in range(max(d)))
    cases = []
    for a in range(0, max(r) + 1, 12):
        jobs = tuple(i for i, t in enumerate(r) if a <= t < a + width)
        if jobs:
            cases.append(Incident(jobs, delay, supply))
    return r, d, cases


def experiment():
    pairs = dates()
    expiry = [end for _, end in pairs if ORIGIN <= end < ORIGIN + DAY]
    assert len(expiry) == 22
    projected = [(a + 2 * (b - a) // 3, b) for a, b in pairs]
    assert inversion_count(projected) == 54
    for seed, delay, rate, width in product(range(50), (24, 36, 48, 60), (4, 6, 8), (36, 60)):
        r, d, cases = calendar(expiry, seed, delay, rate, width)
        info = dict(seed=seed, delay=delay, period=rate, width=width,
                    inversions=inversion_count(list(zip(r, d))))
        try:
            rows = project(r, d, cases)
        except Overload as exc:
            yield dict(**info, overload=list(exc.args))
            continue
        report = certificate(rows, range(len(r)))
        proof = pack(rows, range(len(r)), report)
        verify(rows, range(len(r)), report, proof)
        best, visits = finish(rows, range(len(r)), report)
        yield dict(**info, **report, proof=proof, optimum=len(best), best=best, visits=visits)


if __name__ == "__main__":
    print(json.dumps(list(experiment()), indent=1))
