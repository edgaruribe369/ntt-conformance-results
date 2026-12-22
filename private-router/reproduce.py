# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Rebuild, compare and leave the original results unchanged."""
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def main():
    for module, result in (("study", "study"), ("padding", "padding"),
                           ("package_demo", "package-results"), ("controls", "controls"),
                           ("scale", "scale"), ("deployment", "deployment")):
        print(f"Running {module}.py ...", flush=True)
        output = subprocess.check_output([sys.executable, "-B", module+".py"], cwd=ROOT)
        expected = json.loads((ROOT / (result+".json")).read_text(encoding="utf-8"))
        if json.loads(output) != expected:
            raise SystemExit(f"Mismatch in {result}.json")
        print(f"Matched {result}.json", flush=True)


if __name__ == "__main__":
    main()
