# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Replay this study offline and compare toolchain-independent results."""

import argparse
import json
from pathlib import Path
import re
import subprocess
import sys


HERE = Path(__file__).resolve().parent
BASELINE = HERE / "results.json"
HEX_SHA256 = re.compile(r"[0-9a-f]{64}")


def comparable(report):
    result = dict(report)
    del result["machine"]
    del result["compiler"]
    build_reports = {}
    for label, build in result["builds"].items():
        value = dict(build)
        binary = value.pop("artifact_sha256")
        if not HEX_SHA256.fullmatch(binary):
            raise ValueError(f"Invalid binary digest for {label}")
        evidence = {}
        for name, receipt in value["candidate_replay_receipts"].items():
            compared = dict(receipt)
            if compared.pop("build_sha256") != binary:
                raise ValueError(f"Build binding differs for {label}: {name}")
            evidence[name] = compared
        value["candidate_replay_receipts"] = evidence
        build_reports[label] = value
    result["builds"] = build_reports
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cc", default="cc", help="GCC-compatible compiler executable")
    args = parser.parse_args()
    observed = json.loads(subprocess.check_output(
        [sys.executable, "-B", str(HERE / "study.py"), "--cc", args.cc],
        text=True,
    ))
    expected = json.loads(BASELINE.read_text(encoding="utf-8"))
    observed_model, expected_model = comparable(observed), comparable(expected)
    if observed_model != expected_model:
        changed = sorted(k for k in observed_model.keys() | expected_model.keys()
                         if observed_model.get(k) != expected_model.get(k))
        raise SystemExit("Replay differs in: " + ", ".join(changed))
    print("PASS: pinned source and model, plans, counts, scoped outputs and receipt controls")
    print(f"Toolchain: {observed['compiler']} on {observed['machine']}")


if __name__ == "__main__":
    main()
