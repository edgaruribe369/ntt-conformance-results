"""Offline regression checks for the integrated checkpoint and revised recovery papers."""
from pathlib import Path
from hashlib import sha256
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def main():
    if not __debug__:
        raise ValueError("Enable assertions")
    manifest = (ROOT/'SHA256SUMS').read_text().splitlines()
    for row in manifest:
        expected, path = row.split('  ', 1)
        if sha256((ROOT/path).read_bytes()).hexdigest() != expected:
            raise ValueError(f"File differs from manifest: {path}")
    print(f"Verified {len(manifest)} files",flush=True)
    for folder, tests in {
        "10-replay-budgets": ["audit.py", "study.py --check"],
        "11-critical-checkpoints": ["audit.py", "test_plan.py", "study.py --check"],
        "10-11-checkpoint-recovery": ["independent.py", "layouts.py --check"],
        "12-quorum-risk": ["-m unittest -q test_risk", "study.py --check",
                           "extension.py --check", "observability.py --check"],
        "13-key-retirement": ["audit.py", "snapshot.py --check", "study.py --check",
                              "check_revision.py", "local_trial.py --check"],
    }.items():
        for task in tests:
            print(folder,task,flush=True)
            subprocess.run([sys.executable, "-B", *task.split()],cwd=ROOT/folder,check=True)
    print("All revision checks passed.")


if __name__ == "__main__":
    main()
