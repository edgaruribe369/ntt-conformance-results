# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Validate the complete benchmark and summarize paired block times to stdout."""
import argparse
import csv
from pathlib import Path
from statistics import median, quantiles
import sys

ALGORITHMS = ("ML-DSA-44", "ML-DSA-65", "ML-DSA-87")
METHODS = ("parse", "lru", "sorted", "snake", "plan", "resident")
# Counts derived in README.md, independent of the recorded timing rows.
IMPORTS = {
    "hot":    (192,   4,  4,  4,  4, 0),
    "stripe": (192, 192, 96, 76, 76, 0),
    "seam":   (192, 192, 96, 88, 84, 0),
    "shift":  (192, 192, 96, 88, 80, 0),
}
ORDER = (0, 1, 5, 2, 4, 3)
BLOCKS = 18
HEADER = "algorithm,profile,block,position,method,jobs,imports,elapsed_ns".split(",")
OUTPUT = ("algorithm,profile,comparison,blocks,jobs_per_run,comparison_imports,plan_imports,"
          "imports_saved,comparison_median_ms,plan_median_ms,paired_median_ms_saved,"
          "paired_pct_saved_q1,paired_pct_saved_median,paired_pct_saved_q3,"
          "plan_faster,tied,plan_slower").split(",")


def read_rows(stream):
    """Require a complete experimental grid with the intended balanced ordering."""
    reader = csv.reader(stream, strict=True)
    if next(reader, None) != HEADER:
        raise ValueError("Unexpected benchmark header")
    expected = {}
    for algo in ALGORITHMS:
        for profile, counts in IMPORTS.items():
            for block in range(BLOCKS):
                for position, offset in enumerate(ORDER):
                    i = (offset + block) % len(METHODS)
                    expected[(algo, profile, block, METHODS[i])] = (position, counts[i])

    times = {}
    for line, row in enumerate(reader, 2):
        if len(row) != len(HEADER) or any(
                not row[i].isascii() or not row[i].isdigit() for i in (2, 3, 5, 6, 7)):
            raise ValueError(f"Malformed row {line}")
        algo, profile, block, position, method, jobs, imports, elapsed = row
        key = algo, profile, int(block), method
        if key in times or key not in expected:
            raise ValueError(f"Duplicate or unexpected trial at row {line}")
        if (int(position), int(imports)) != expected[key]:
            raise ValueError(f"Wrong method position or import count at row {line}")
        if int(jobs) != 192 or not 0 < int(elapsed) < 2**64:
            raise ValueError(f"Invalid job count or elapsed time at row {line}")
        times[key] = int(elapsed)
    if len(times) != len(expected):
        raise ValueError(f"Missing {len(expected) - len(times)} trials")
    return times


def summarize(times):
    """Positive savings mean the plan took less time than the comparison method."""
    for algo in ALGORITHMS:
        for profile, counts in IMPORTS.items():
            plan_imports = counts[METHODS.index("plan")]
            plan = [times[algo, profile, b, "plan"] for b in range(BLOCKS)]
            for method, imports in zip(METHODS, counts):
                if method == "plan":
                    continue
                ref = [times[algo, profile, b, method] for b in range(BLOCKS)]
                saved = [r - p for r, p in zip(ref, plan)]
                ratios = [100 * d / r for d, r in zip(saved, ref)]
                quartiles = quantiles(ratios, n=4, method="inclusive")
                yield [algo, profile, method, BLOCKS, 192, imports, plan_imports,
                       imports - plan_imports,
                       *(f"{median(v) / 1e6:.6f}" for v in (ref, plan, saved)),
                       *(f"{value:.4f}" for value in quartiles),
                       sum(d > 0 for d in saved), saved.count(0), sum(d < 0 for d in saved)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", nargs="?", type=Path, default=Path(__file__).with_name("timings.csv"))
    args = parser.parse_args()
    try:
        with args.csv.open(encoding="utf-8", newline="") as stream:
            times = read_rows(stream)
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(OUTPUT)
    writer.writerows(summarize(times))


if __name__ == "__main__":
    main()
