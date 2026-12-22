# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Separate two-reader check with strict ordering alternation, same fixtures."""
from pathlib import Path
import json
import platform
import cryptography
from statistics import median

from benchmark import d, fixture, session, source_hash, load, perf_counter_ns
from summarize import paired


def confirm(size, count):
    policy, manifest, trust, data, records, keys = fixture(size)
    names = tuple(data)[:count]
    expected = {k: data[k] for k in names}
    rows = []
    for i in range(-2, 16):
        pair = (session.together, load) if i % 2 == 0 else (load, session.together)
        row = {"first": "together" if pair[0] is session.together else "overlap"}
        for method in pair:
            start = perf_counter_ns()
            out = method(policy, manifest, trust, {k: (records[k], keys[k]) for k in names},
                         minimum_generation=7)
            elapsed = perf_counter_ns()-start
            if out != expected or tuple(out) != names:
                raise ArithmeticError("output mismatch")
            row["together" if method is session.together else "overlap"] = elapsed
            del out
        if i >= 0:
            rows.append(row)
    return dict(bytes=size, selected=count, pairs=len(rows), samples_ns=rows,
                median_ns={k: median(r[k] for r in rows) for k in ("together", "overlap")},
                summary=paired(rows, "together", "overlap"))


if __name__ == "__main__":
    print(json.dumps(dict(
        os=platform.system(), arch=platform.machine(), python=platform.python_version(),
        cryptography=cryptography.__version__, warmup_pairs=2, timer="perf_counter_ns",
        baseline_sha256=source_hash(session.__file__), library_sha256=source_hash(d.__file__),
        activation_sha256=source_hash(Path(__file__).with_name("activation.py")),
        benchmark_sha256=source_hash(Path(__file__).with_name("benchmark.py")),
        confirmation_sha256=source_hash(__file__),
        cases=[confirm(size, n) for size in (4096, 1 << 20, 4 << 20) for n in (1, 8)]), indent=2))
