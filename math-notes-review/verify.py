"""Recheck both papers with Python 3.10+ and the standard library."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parent
a = root / "01-singleton-schedules"
b = root / "02-entropy-symmetry"


def check(folder, *args):
    print("Checking", folder.name, args[0], flush=True)
    subprocess.run([sys.executable, "-B", *args], cwd=folder, check=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    check(a, "test_schedules.py")
    check(a, "bench.py", "--check")
    check(a, "stress.py", "--check")
    check(a, "dual.py", "--check")
    check(b, "certificates.py", "-v")
    with tempfile.TemporaryDirectory() as tmp:
        test = Path(tmp) / "examples.csv"
        check(b, "examples.py", "-v", "--csv", str(test))
        with test.open(newline="") as inp, (b/"examples.csv").open(newline="") as ref:
            actual, expected = csv.reader(inp), csv.reader(ref)
            assert next(actual) == next(expected)
            for x, y in zip(actual, expected, strict=True):
                assert x[0] == y[0]
                assert all(math.isclose(float(l), float(r), rel_tol=1e-10, abs_tol=1e-12)
                           for l, r in zip(x[1:], y[1:], strict=True))
    check(b, "uncertainty.py", "--check")
    check(root, "figures.py", "--check")
    print("All numerical tables and figures reproduced. No external proofs were run.")
