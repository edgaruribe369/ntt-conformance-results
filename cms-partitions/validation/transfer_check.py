"""Check the transfer sweep by visiting every payload separately.

Run python3 -B validation/transfer_check.py [sweep.txt] from the project.
Requires a C++17 compiler. No network or third-party Python dependencies.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys

EXPECTED = """1 counts 11823213 0
1 smallest 3 1799 1 3 22288 18744 443/2786
1 best 3 1800 1 3 22292 18750 1771/11146
1 worst 3 1799 1 3 22288 18744 443/2786
4 counts 2955671 0
4 smallest 10 5837 1 2 254492 217044 9362/63623
4 best 10 5837 1 2 254492 217044 9362/63623
4 worst 10 5837 1 2 254492 217044 9362/63623
16 counts 737363 0
16 smallest 36 19137 1 2 3291704 2806360 60668/411463
16 best 36 19137 1 2 3291704 2806360 60668/411463
16 worst 36 19137 1 2 3291704 2806360 60668/411463
"""


def direct():
    with TemporaryDirectory(dir=".") as folder:
        exe = Path(folder).resolve() / "transfer"
        src = Path(__file__).resolve().with_name("transfer_scan.cpp")
        subprocess.run(["c++", "-std=c++17", "-O3", str(src), "-o", str(exe)], check=True)
        return subprocess.check_output([str(exe)], text=True)


def validate(reference=None):
    actual = direct()
    assert actual == EXPECTED, actual
    if reference:
        lines = [row.split() for row in actual.splitlines()]
        rows = [row.split() for row in Path(reference).read_text().splitlines()]
        assert len(rows) == 3
        for j, row in enumerate(rows):
            counts, smallest = lines[4*j:4*j+2]
            want = [smallest[0], smallest[-1], *smallest[2:-1], *counts[2:]]
            # Skip the final interval-count field, unavailable to a direct scan.
            assert row[:len(want)] == want, (row, want)
    print(actual, end="")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    validate(*sys.argv[1:])
