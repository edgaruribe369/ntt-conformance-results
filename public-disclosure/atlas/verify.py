# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Run the bundled experiments on synthetic inputs and handwritten digits and compare with the recorded data."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
GROUPS = {
    "I": ("prefixes", "rigidity", "optimize", "visits"),
    "II": ("menus", "regular", "extra", "caps", "threshold"),
    "III": ("views", "simulator", "joint", "repeat", "streams", "telemetry", "partitions"),
}
NUMERICAL = {"optimize", "simulator", "visits"}


def compare(a, b, name, key=""):
    if type(a) is not type(b):
        raise ValueError(f"{name}{key} type mismatch")
    if isinstance(a, dict):
        if a.keys() != b.keys():
            raise ValueError(f"{name}{key} field mismatch")
        for k in a:
            compare(a[k], b[k], name, key+"."+k)
    elif isinstance(a, list):
        if len(a) != len(b):
            raise ValueError(f"{name}{key} length mismatch")
        for i, (x, y) in enumerate(zip(a, b)):
            compare(x, y, name, key+f"[{i}]")
    elif isinstance(a, float):
        atol = 1e-7 if name in NUMERICAL and key.endswith((".lp_cost_8dp",".largest_absolute_gap")) else 1e-13
        if not math.isfinite(b) or not math.isclose(a, b, abs_tol=atol, rel_tol=1e-10):
            raise ValueError(f"{name}{key} expected {a}, observed {b}")
    elif a != b:
        raise ValueError(f"{name}{key} expected {a}, observed {b}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--paper", choices=GROUPS)
    ap.add_argument("--standard-only", action="store_true", help="omit checks requiring NumPy, SciPy or scikit-learn")
    args = ap.parse_args()
    os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    count = 0
    for paper, files in GROUPS.items():
        if args.paper and paper != args.paper:
            continue
        for f in files:
            if args.standard_only and f in NUMERICAL:
                continue
            expected = json.loads((HERE/(f+"-results.json")).read_text(encoding="utf-8"))
            raw = subprocess.check_output([sys.executable, "-B", str(HERE/(f+".py"))], cwd=HERE)
            compare(expected, json.loads(raw), f)
            print(f"{paper:3} {f:12} PASS", flush=True)
            count += 1
    if args.paper in (None, "III"):
        subprocess.run([sys.executable, "-B", str(HERE/"test_partitions.py")], cwd=HERE, check=True)
    print(f"{count} experiments passed")


if __name__ == "__main__":
    main()
