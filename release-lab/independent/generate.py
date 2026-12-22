# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Generate paired synthetic unsigned little-endian prediction streams, offline."""
import argparse
import json
from pathlib import Path
from random import Random

BLOCKS = 64
CHUNK = 16384
LENGTHS = (1, 7, 32, 64, 128, 256, 1024, 2584)
BURSTS = (1, 7, 16, 8, 32, 64, 256, 128)


def schedule(blocks):
    """Each 131,072-position block contains 129 examples and 1,024 differences."""
    for block in range(blocks):
        for cycle in range(16):
            for j, length in enumerate(LENGTHS):
                if cycle == 15 and j == 7:
                    length -= 13
                affected = cycle == (block*7 + 3*j) % 16
                yield length, BURSTS[j] if affected else 0
        yield 65549, 512


def generate(directory, blocks=BLOCKS):
    """Create a new directory. Raw bytes are arbitrary labels, not model outputs."""
    if type(blocks) is not int or not 1 <= blocks <= 100000:
        raise ValueError("invalid number of blocks")
    directory = Path(directory)
    directory.mkdir(exist_ok=False, parents=True)
    rng = Random(863297)
    total = changes = 0
    with ((directory/"roster.json").open("w", encoding="utf-8", newline="\n") as roster,
          (directory/"reference.u32").open("wb") as ref,
          (directory/"candidate.u32").open("wb") as cand):
        roster.write('{"evaluation_id":"synthetic-cluster-v1","tokenizer_id":"synthetic-u32-v1","examples":[')
        for i, (n, count) in enumerate(schedule(blocks)):
            example = f"ex-{i:08d}"
            roster.write((",\n" if i else "\n") + json.dumps([example, n]))
            start = (i*37 + 23) % (n-count+1)
            for offset in range(0, n, CHUNK):
                width = min(n-offset, CHUNK)
                data = bytearray(rng.randbytes(4*width))
                ref.write(data)
                # Toggle the low bit of each affected little-endian token.
                for k in range(max(offset, start), min(offset+width, start+count)):
                    data[4*(k-offset)] ^= 1
                cand.write(data)
            total += n
            changes += count
        roster.write("\n]}\n")
    return dict(examples=i+1, predictions=total, mismatches=changes, bytes_per_stream=4*total)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--blocks", type=int, default=BLOCKS)
    opts = parser.parse_args()
    print(json.dumps(generate(opts.output, opts.blocks), indent=2))
