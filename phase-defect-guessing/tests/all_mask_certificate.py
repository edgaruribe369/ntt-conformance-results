# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Generate exact intervals and run the dimension-27 mask certificate."""

from math import comb, isqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from check_cyclotomic_gap import SCALE, trig_intervals


GRID = 10**7
DIMENSION = 27


def bounded_centers():
    """Round each root coordinate to a grid point within two grid units."""
    ratio = SCALE // GRID
    assert ratio * GRID == SCALE
    roots = []
    for exponent in range(DIMENSION):
        coordinates = []
        for lower, upper in trig_intervals(exponent, DIMENSION):
            value = (lower + upper) // (2 * ratio)
            value = min(GRID, max(-GRID, value))
            assert (value - 2) * ratio <= lower <= upper <= (value + 2) * ratio
            coordinates.append(value)
        roots.append(coordinates)
    return roots


def all_mask_certificate():
    source = Path(__file__).with_name("check_all_masks.cpp")
    table = "".join(f"{x} {y}\n" for x, y in bounded_centers())
    with TemporaryDirectory(dir=source.parent) as temp:
        executable = Path(temp) / "check_all_masks"
        subprocess.run(
            ["c++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror",
             source, "-o", executable],
            check=True,
        )
        run = subprocess.run(
            [executable], input=table, check=True, text=True, capture_output=True
        )
    visited, lower = map(int, run.stdout.split())
    assert visited == comb(26, 8)
    # At most nine (x,z) pairs produce a given t, so the squared sum
    # over 81 pairs exceeds nine times the sum of the nine smallest
    # squared values for a fixed Y. Cycle entries have magnitude r/9.
    lower_grid = isqrt(lower // 9)
    return visited, lower_grid


if __name__ == "__main__":
    visited, lower_grid = all_mask_certificate()
    assert lower_grid >= 4_641_000
    print(f"Checked {visited:,} size-nine masks containing zero.")
    print(f"Cycle Frobenius norm ≥ {lower_grid}/{GRID}.")
