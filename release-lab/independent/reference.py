# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent streaming calculation for paired little-endian uint32 streams."""
import argparse
import json
from pathlib import Path
from struct import iter_unpack

MILLION = 1_000_000
CHUNK = 16_384


def _label(x):
    return isinstance(x, str) and x and x.isprintable() and x == x.strip()


def _unique(pairs):
    if len(dict(pairs)) != len(pairs):
        raise ValueError("duplicate roster key")
    return dict(pairs)


def _roster(path):
    with path.open(encoding="utf-8") as f:
        header = json.load(f, object_pairs_hook=_unique)
    if (not isinstance(header, dict)
            or set(header) != {"evaluation_id", "tokenizer_id", "examples"}
            or not _label(header["evaluation_id"]) or not _label(header["tokenizer_id"])):
        raise ValueError("invalid roster")
    examples = header["examples"]
    if not isinstance(examples, list) or not examples:
        raise ValueError("invalid examples")
    previous = ""
    for pair in examples:
        if (not isinstance(pair, list) or len(pair) != 2
                or not _label(pair[0]) or pair[0] <= previous
                or type(pair[1]) is not int or pair[1] < 1):
            raise ValueError("expected ordered unique IDs and positive integer counts")
        previous = pair[0]
    return examples


def _count(a, b, n):
    changes = 0
    while n:
        take = min(n, CHUNK)
        left = a.read(take*4)
        right = b.read(take*4)
        if len(left) != 4*take or len(right) != 4*take:
            raise ValueError("short prediction stream")
        changes += sum(x != y for x, y in zip(iter_unpack("<I", left),
                                               iter_unpack("<I", right)))
        n -= take
    return changes


def compute(directory, minimum_ppm=990_000):
    """Load only the roster in full. Compare two bounded buffers at a time."""
    if type(minimum_ppm) is not int or not 0 <= minimum_ppm <= MILLION:
        raise ValueError("invalid target")
    root = Path(directory)
    examples = _roster(root/"roster.json")
    total = changes = affected = below = 0
    worst = MILLION
    with (root/"reference.u32").open("rb") as a, (root/"candidate.u32").open("rb") as b:
        for _, n in examples:
            k = _count(a, b, n)
            total += n
            changes += k
            affected += k > 0
            below += (n-k)*MILLION < n*minimum_ppm
            worst = min(worst, (n-k)*MILLION//n)
        if a.read(1) or b.read(1):
            raise ValueError("trailing prediction data")
    required = (total*minimum_ppm + MILLION-1)//MILLION
    return dict(minimum_ppm=minimum_ppm, trials=total, examples=len(examples),
                mismatches=changes, examples_with_mismatches=affected,
                examples_below_target=below, worst_floor_ppm=worst,
                global_floor_ppm=(total-changes)*MILLION//total,
                passed=total-changes, required=required,
                decision="MEETS" if total-changes >= required else "BELOW")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--minimum-ppm", type=int, default=990_000)
    args = parser.parse_args()
    print(json.dumps(compute(args.directory, args.minimum_ppm), indent=2))
