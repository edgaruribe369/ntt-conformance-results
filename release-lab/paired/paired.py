# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Compare paired per-text agreement with a shared reference. Offline only."""
import argparse
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import sys

PPM = 1_000_000
LIMIT = 2**31 - 1
SCHEMA = "paired-agreement-v1"
HERE = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def integer(x, low=0, high=LIMIT):
    return type(x) is int and low <= x <= high


def unique_object(items):
    result = dict(items)
    require(len(result) == len(items), "Duplicate JSON key")
    return result


def read_profile(path):
    with path.open("rb") as f:
        data = f.read(16 * 1024 * 1024 + 1)
    require(len(data) <= 16 * 1024 * 1024, "Profile exceeds 16 MiB")
    return json.loads(data.decode("utf-8"), object_pairs_hook=unique_object)


def pair_metrics(cells, minimum_ppm):
    """Count transitions. Compute sharp bounds conditional on length strata."""
    require(integer(minimum_ppm, 0, PPM), "Expected ppm in [0, 1000000]")
    require(type(cells) is list and cells, "Empty or missing histogram")
    seen, strata = set(), defaultdict(lambda: [0, 0, 0])
    losses = recoveries = loss_area = recovery_area = 0
    for cell in cells:
        require(type(cell) is list and len(cell) == 4, "Cell needs four integers")
        length, bmiss, cmiss, freq = cell
        require(integer(length, 1) and integer(bmiss, 0, length)
                and integer(cmiss, 0, length) and integer(freq, 1), "Invalid cell values")
        key = (length, bmiss, cmiss)
        require(key not in seen, "Duplicate cell. Combine frequencies first")
        seen.add(key)
        b = (length - bmiss) * PPM // length
        c = (length - cmiss) * PPM // length
        counts = strata[length]
        counts[0] += freq
        counts[1] += freq * (b < minimum_ppm)
        counts[2] += freq * (c < minimum_ppm)
        losses += freq * (c < minimum_ppm <= b)
        recoveries += freq * (b < minimum_ppm <= c)
        loss_area += freq * max(b - c, 0)
        recovery_area += freq * max(c - b, 0)
    texts, base, candidate = map(sum, zip(*strata.values()))
    require(texts <= LIMIT, "Too many occurrences in a pair")
    lower = sum(max(0, c - b) for n, b, c in strata.values())
    upper = sum(min(c, n - b) for n, b, c in strata.values())
    return dict(texts=texts, baseline_below=base, candidate_below=candidate,
                newly_failing=losses, recovered=recoveries,
                min_new=lower, max_new=upper, new_area_ppm=loss_area,
                recovery_area_ppm=recovery_area)


def assess(doc, minimum_ppm=990000, cap=None):
    require(cap is None or integer(cap), "Expected a nonnegative cap per pair")
    require(type(doc) is dict and set(doc) == {"schema", "pairs"}
            and doc["schema"] == SCHEMA, "Expected paired-agreement-v1")
    require(type(doc["pairs"]) is list and doc["pairs"], "Need at least one pair")
    pairs, seen, totals = [], set(), defaultdict(Counter)
    over = 0
    for pair in doc["pairs"]:
        require(type(pair) is dict and set(pair) == {"cohort", "base", "adapter", "cells"},
                "Unexpected pair fields")
        labels = tuple(pair[k] for k in ("cohort", "base", "adapter"))
        require(all(type(v) is str and v.isprintable() and 0 < len(v) <= 256
                    and v == v.strip() for v in labels), "Invalid label")
        require(labels not in seen, "Duplicate cohort/base/adapter")
        seen.add(labels)
        stats = pair_metrics(pair["cells"], minimum_ppm)
        group = totals[pair["cohort"]]
        group.update(stats)
        group["pairs"] += 1
        group["pairs_with_new"] += int(stats["newly_failing"] > 0)
        group["fewer_but_new"] += int(stats["newly_failing"] > 0 and
                                      stats["candidate_below"] < stats["baseline_below"])
        if cap is not None:
            stats["within_cap"] = stats["newly_failing"] <= cap
            over += int(not stats["within_cap"])
        pairs.append({**{k: pair[k] for k in ("cohort", "base", "adapter")}, **stats})
    return dict(minimum_ppm=minimum_ppm, max_newly_failing_per_pair=cap,
                decision="REPORT" if cap is None else ("HOLD" if over else "WITHIN_CAP"),
                cohorts=dict(totals), pairs=pairs)


def paired_cells(original, baseline, candidate, length, count):
    """The second source statistic depends on the common reference and input."""
    require(all(type(v) is list and len(v) == count for v in (original, baseline, candidate)),
            "Wrong number of source rows")
    seen, counts = set(), Counter()
    for o, b, c in zip(original, baseline, candidate, strict=True):
        for row in (o, b, c):
            require(type(row) is list and len(row) == 4 and
                    all(type(x) in (int, float) and math.isfinite(x) for x in row)
                    and 0 <= row[3] <= length and int(row[3]) == row[3], "Bad source row")
        require(o[1] == b[1] == c[1] and o[1] not in seen, "Reference order is ambiguous")
        seen.add(o[1])
        counts[length, int(b[3]), int(c[3])] += 1
    return [[*key, counts[key]] for key in sorted(counts)]


def rebuild(checkout):
    # Allow both the distributed repository layout and a parallel development tree.
    root = HERE.parent
    if not (root / "cohorts.py").is_file():
        root = HERE.parents[1] / "public" / "release-lab"
    sys.path.insert(0, str(root))
    try:
        import cohorts
    finally:
        sys.path.pop(0)
    require(Path(cohorts.__file__).resolve() == (root / "cohorts.py").resolve(),
            "Expected the project's cohort reader")
    data = cohorts.read_inputs(checkout)
    plan = data["exam/adapters.json"]
    expected = [tuple(p) for g in ("gentle", "strong") for p in plan[g]]
    require(len(set(expected)) == len(expected) == 18, "Small roster")
    pairs = []
    for path, rec in sorted(data.items()):
        if not path.startswith("exam/results/"):
            continue
        table = rec["texts"]
        require(rec["positions"] == 192, "Small text length")
        cells = paired_cells(table["original"], table["bf16 nearest"],
                             table["bf16 loud"], 192, 96)
        pairs.append(dict(cohort="small", base=rec["base"], adapter=rec["adapter"], cells=cells))
    require(sorted((p["base"], p["adapter"]) for p in pairs) == sorted(expected),
            "Small pair list differs from plan")
    large = data["exam/qwen4/results.json"]
    names = data["exam/qwen4/adapters.json"]["use"]
    require(large["positions"] == 240 and large["smoke"] is False
            and large["names"] == names and len(names) == len(set(names)) == 5, "Qwen4 roster")
    table = large["texts"]
    for name in names:
        cells = paired_cells(table[name + "|original"], table[name + "|usual"],
                             table[name + "|loud"], 240, 52)
        pairs.append(dict(cohort="qwen4", base="Qwen4-35B-A3B", adapter=name, cells=cells))
    result = dict(schema=SCHEMA, pairs=pairs)
    assess(result)
    return result


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="mode", required=True)
    build = sub.add_parser("build", help="Rebuild the paired counts from the pinned source")
    build.add_argument("checkout", type=Path)
    report = sub.add_parser("assess", help="Reevaluate an existing JSON profile")
    report.add_argument("profile", type=Path, nargs="?", default=HERE / "profiles.json")
    report.add_argument("--minimum-ppm", type=int, default=990000)
    report.add_argument("--max-newly-failing", type=int, help="Maximum per model/adapter pair")
    args = ap.parse_args(argv)
    try:
        if args.mode == "build":
            result = rebuild(args.checkout)
        else:
            result = assess(read_profile(args.profile), args.minimum_ppm, args.max_newly_failing)
    except (OSError, ValueError, KeyError, TypeError, OverflowError, RecursionError,
            ImportError) as exc:
        ap.error(str(exc))
    print(json.dumps(result, allow_nan=False, separators=(",", ":")))
    return int(result.get("decision") == "HOLD")


if __name__ == "__main__":
    raise SystemExit(main())
