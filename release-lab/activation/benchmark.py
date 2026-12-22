# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Balanced in-memory trial of four readers. Save stdout as JSON."""
from hashlib import sha256
import json
from pathlib import Path
import platform
from statistics import median
from time import perf_counter_ns

import cryptography
from activation import d, load, session, THRESHOLD, WORKERS

MODES = ("together", "context", "view", "overlap")
# Four balanced orders. Each method occupies each position once and each
# ordered pair of distinct methods is adjacent exactly once per four rounds.
ORDERS = ((0, 1, 3, 2), (1, 2, 0, 3), (2, 3, 1, 0), (3, 0, 2, 1))
TRIALS = 16
WARM = 4


def fixture(size):
    components = {f"part-{i}": d.Spec({"format": "bytes"}, size) for i in range(8)}
    policy = d.Policy("owner", "local", "fixture", 7, components, "part-0",
                      "agreement", "illustrative", 990000, 100)
    data = {name: bytes([i+1])*size for i, name in enumerate(components)}
    signers, trust = d.generate_signers()
    manifest, records, keys = d.publish(policy, data, d.Score(99, 100), signers)
    return policy, manifest, trust, data, records, keys


def run(size, count):
    policy, manifest, trust, data, records, keys = fixture(size)
    names = tuple(data)[:count]
    expected = {slot: data[slot] for slot in names}
    reference_hashes = tuple(sha256(records[k]).digest() for k in names)

    def timed(method):
        reader = session.together if method == "together" else load
        kwargs = {} if method == "together" else {"mode": method}
        start = perf_counter_ns()
        restored = reader(policy, manifest, trust, {k: (records[k], keys[k]) for k in names},
                          minimum_generation=7, **kwargs)
        elapsed = perf_counter_ns()-start
        if restored != expected or tuple(restored) != names:
            raise ArithmeticError("output mismatch")
        return elapsed

    rows = []
    for iteration in range(-WARM, TRIALS):
        order = [MODES[i] for i in ORDERS[iteration % 4]]
        durations = {m: timed(m) for m in order}
        start = perf_counter_ns()
        hashes = tuple(sha256(records[k]).digest() for k in names)
        duration = perf_counter_ns()-start
        if hashes != reference_hashes:
            raise ArithmeticError("hash probe mismatch")
        if iteration >= 0:
            rows.append(dict(order=order, **durations, hash_only=duration))
    return dict(bytes_per_record=size, selected=count, roster=8, manifest_bytes=len(manifest),
                sealed_bytes=sum(len(records[k]) for k in names),
                median_ns={k: median(r[k] for r in rows) for k in (*MODES, "hash_only")},
                samples_ns=rows)


def source_hash(path):
    return sha256(Path(path).read_bytes()).hexdigest()


if __name__ == "__main__":
    print(json.dumps(dict(
        os=platform.system(), arch=platform.machine(), python=platform.python_version(),
        cryptography=cryptography.__version__, workers=WORKERS, minimum_bytes=THRESHOLD,
        trials=TRIALS, warmups=WARM, timer="perf_counter_ns",
        baseline_sha256=source_hash(session.__file__), library_sha256=source_hash(d.__file__),
        activation_sha256=source_hash(Path(__file__).with_name("activation.py")),
        benchmark_sha256=source_hash(__file__),
        cases=[run(size, n) for size in (4096, 1 << 20, 4 << 20) for n in (1, 8)]), indent=2))
