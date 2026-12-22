# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Validate the extracted local kit's manifest, test suites and generated reports."""
import hashlib
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
REPLAYS = {
    "paired": (["paired.py", "assess"], "summary.json"),
    "intersection": (["intersection.py"], "sizes.json"),
    "checkpoints": (["checkpoints.py"], "results.json"),
    "joined": (["joined.py"], "summary.json"),
    "policies": (["policies.py"], "results.json"),
}


def verify():
    manifest = (ROOT / "SHA256SUMS").read_text(encoding="ascii")
    expected = set()
    for line in manifest.splitlines():
        digest, name = line.split("  ", 1)
        file = (ROOT / name).resolve()
        if (not file.is_relative_to(ROOT) or name in expected
                or hashlib.sha256(file.read_bytes()).hexdigest() != digest):
            raise ValueError("Check failed for " + name)
        expected.add(name)
    print(f"Verified {len(expected)} file hashes", flush=True)
    for project, (script, output) in REPLAYS.items():
        cwd = ROOT / "release-lab" / project
        print(f"Checking {project}", flush=True)
        command = [sys.executable, "-B"]
        subprocess.run([*command, "-m", "unittest", "discover", "-v"], cwd=cwd, check=True)
        replay = subprocess.check_output([*command, *script], cwd=cwd, text=True, encoding="utf-8")
        if replay != (cwd / output).read_text(encoding="utf-8"):
            raise ValueError("Result does not reproduce: " + project)
    print(f"All {len(REPLAYS)} reports matched.")


if __name__ == "__main__":
    verify()
