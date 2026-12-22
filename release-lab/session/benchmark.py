# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Local paired timings on fresh signed fixtures. No network or persistent keys."""
from hashlib import sha256
import json
import platform
from statistics import median
from time import perf_counter_ns
from pathlib import Path
import cryptography
from cryptography.hazmat.backends.openssl.backend import backend
from session import d, separate, together

PAIRS = 16


def fixture(size):
    slots = {f"part-{i}": d.Spec({"format": "bytes"}, size) for i in range(8)}
    policy = d.Policy("owner", "site", "fixture", 7, slots, "part-0", "agreement",
                      "illustrative", 990000, 100)
    data = {k: bytes([i + 1]) * size for i, k in enumerate(slots)}
    signers, trust = d.generate_signers()
    manifest, records, keys = d.publish(policy, data, d.Score(99, 100), signers)
    return policy, manifest, trust, data, records, keys


def measure(size, count):
    policy, manifest, trust, data, records, keys = fixture(size)
    names = tuple(data)[:count]
    expected = {k: data[k] for k in names}

    def timed(reader):
        start = perf_counter_ns()
        out = reader(policy, manifest, trust, {k: (records[k], keys[k]) for k in names},
                     minimum_generation=7)
        elapsed = perf_counter_ns() - start
        if out != expected or tuple(out) != names:
            raise RuntimeError("Unexpected plaintext or order")
        return elapsed

    expected_hashes = tuple(sha256(records[k]).digest() for k in names)

    def digest_probe():
        start = perf_counter_ns()
        values = tuple(sha256(records[k]).digest() for k in names)
        elapsed = perf_counter_ns() - start
        if values != expected_hashes:
            raise RuntimeError("Digest changed")
        return elapsed

    samples = []
    for index in range(-2, PAIRS):
        methods = (separate, together) if index % 2 == 0 else (together, separate)
        times = {reader.__name__: timed(reader) for reader in methods}
        probe = digest_probe()
        if index >= 0:
            samples.append({"first": methods[0].__name__, **times, "sha256_only": probe})
    med = {name: median(row[name] for row in samples)
           for name in ("separate", "together", "sha256_only")}
    ratios = [row["separate"] / row["together"] for row in samples]
    return {"plaintext_bytes_per_slot": size, "selected": count,
            "roster": len(data), "manifest_bytes": len(manifest),
            "sealed_bytes_hashed_each_path": sum(len(records[k]) for k in names),
            "median_ns": med, "median_paired_ratio": median(ratios),
            "pairs_faster_together": sum(r > 1 for r in ratios),
            "paired_savings_ns": median(row["separate"] - row["together"] for row in samples),
            "samples_ns": samples}


if __name__ == "__main__":
    cases = [measure(size, n) for size in (4096, 1048576) for n in (1, 8)]
    print(json.dumps({"pairs": PAIRS, "warmup_pairs": 2, "timer": "perf_counter_ns",
                      "system": platform.system(), "machine": platform.machine(),
                      "python": platform.python_version(), "cryptography": cryptography.__version__,
                      "openssl": backend.openssl_version_text(),
                      "reader_sha256": sha256(Path(d.__file__).read_bytes()).hexdigest(),
                      "cases": cases}, indent=2))
