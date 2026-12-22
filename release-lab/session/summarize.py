# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Audit sample completeness and summarize paired observations without trimming."""
import json
from pathlib import Path
from statistics import median
import sys

HEAD = ("KiB | slots | separate ms | together ms | SHA only ms | paired ratio | "
        "together faster | separate first | together first")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def summarize(paths):
    groups = {}
    metadata = None
    for path in paths:
        run = json.loads(Path(path).read_text(encoding="utf-8"))
        cases = run.pop("cases")
        check(metadata is None or metadata == run, "Different runtime or sampling protocol")
        metadata = run
        check(run["pairs"] == 16 and run["warmup_pairs"] == 2, "Unexpected trial count")
        cells = set()
        for case in cases:
            size, n = case["plaintext_bytes_per_slot"], case["selected"]
            key = (size, n)
            check(key not in cells and case["roster"] == 8, "Unexpected case")
            cells.add(key)
            check(case["sealed_bytes_hashed_each_path"] == n * (size + 28), "Record sizes")
            samples = case["samples_ns"]
            check(len(samples) == run["pairs"], "Incomplete run")
            for i, row in enumerate(samples):
                check(row["first"] == ("separate", "together")[i % 2], "Unexpected order")
                check(all(type(row[k]) is int and row[k] > 0
                          for k in ("separate", "together", "sha256_only")), "Bad timing")
            groups.setdefault(key, []).extend(samples)
        check(cells == {(s, n) for s in (4096, 1048576) for n in (1, 8)}, "Missing case")

    print(HEAD)
    for (size, n), samples in sorted(groups.items()):
        timings = [median(s[k] for s in samples)/1e6
                   for k in ("separate", "together", "sha256_only")]
        ratios = [s["separate"] / s["together"] for s in samples]
        split = [median(s["separate"] / s["together"] for s in samples if s["first"] == k)
                 for k in ("separate", "together")]
        print(" | ".join([str(size//1024), str(n), *(f"{v:.3f}" for v in timings),
                          f"{median(ratios):.2f}", f"{sum(r > 1 for r in ratios)}/{len(samples)}",
                          *(f"{v:.2f}" for v in split)]))


if __name__ == "__main__":
    base = Path(__file__).resolve().parent
    summarize(sys.argv[1:] or [base / "results.json", base / "repeat.json"])
