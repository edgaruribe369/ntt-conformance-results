"""Check bytes, three analytical addenda and working papers 15 and 16 offline."""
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
        ".": ["verify-flagship.py"],
        "15-joint-telemetry": ["observation_check.py", "profiles.py", "budget.py", "audit.py"],
        "16-recovery-capacity": ["audit.py", "delivery.py --check", "study.py --check",
                                 "reserve.py", "mixed.py"],
    }
    for folder, programs in scripts.items():
        for cmd in programs:
            print(folder, cmd, flush=True)
            subprocess.run([sys.executable, "-B", *cmd.split()], cwd=ROOT/folder, check=True)
    print("Recovery checks passed.")


if __name__ == "__main__":
    main()
