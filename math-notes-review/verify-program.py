"""Offline tests for information sufficiency, Paper 17 and synthetic audit fixtures."""
from pathlib import Path
from hashlib import sha256
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def main():
    if not __debug__:
        raise ValueError("Run with assertions enabled.")
    files = (ROOT/"SHA256SUMS").read_text().splitlines()
    for row in files:
        digest, name = row.split("  ", 1)
        if sha256((ROOT/name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected contents in {name}")
    print(f"Verified {len(files)} files", flush=True)
    scripts = {
        "17-finite-telemetry": [
            "quota.py", "exhaustive.py", "check_transfer.py", "finite.py",
            "verify_fibers.py", "extra.py", "contract.py -v",
        ]
    }
    for folder, programs in scripts.items():
        for cmd in programs:
            print(folder, cmd, flush=True)
            subprocess.run([sys.executable, "-B", *cmd.split()], cwd=ROOT/folder, check=True)
    print("All Paper 17 checks passed.")


if __name__ == "__main__":
    main()
