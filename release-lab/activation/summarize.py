# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Summarize the paired warm measurements in two fresh-process runs."""
import json
from pathlib import Path
from statistics import median
import sys


def paired(rows, baseline, variant):
    r = [x[baseline]/x[variant] for x in rows]
    return dict(ratio=median(r), wins=sum(z > 1 for z in r),
                median_saved_ms=median(x[baseline]-x[variant] for x in rows)/1e6)


def summarize(files):
    runs = [json.loads(Path(p).read_text(encoding="utf-8")) for p in files]
    meta = {k: v for k, v in runs[0].items() if k != "cases"}
    if any({k: v for k, v in run.items() if k != "cases"} != meta for run in runs):
        raise ValueError("measurement configurations differ")
    out = []
    names = ("together", "context", "view", "overlap")
    for cases in zip(*(r["cases"] for r in runs), strict=True):
        case = cases[0]
        dims = tuple(case[k] for k in ("bytes_per_record", "selected"))
        if any((c["bytes_per_record"], c["selected"]) != dims for c in cases):
            raise ValueError("case order differs")
        rows = [row for c in cases for row in c["samples_ns"]]
        if len(rows) != meta["trials"]*len(runs) or any(set(x["order"]) != set(names) for x in rows):
            raise ValueError("malformed measurement blocks")
        by_order = [[row for row in rows if
                     (row["order"].index("together") < row["order"].index("overlap")) == first]
                    for first in (True, False)]
        out.append(dict(bytes=dims[0], selected=dims[1], pairs=len(rows),
                        median_ms={k: median(x[k] for x in rows)/1e6
                                   for k in (*names, "hash_only")},
                        baseline_vs_overlap=paired(rows,"together","overlap"),
                        context_vs_view=paired(rows,"context","view"),
                        view_vs_overlap=paired(rows,"view","overlap"),
                        ratio_by_run=[paired(c["samples_ns"],"together","overlap")["ratio"]
                                      for c in cases],
                        ratio_by_order=[paired(block,"together","overlap")["ratio"]
                                        for block in by_order]))
    return out


if __name__ == "__main__":
    print(json.dumps(summarize(sys.argv[1:] or ["results.json", "repeat.json"]), indent=2))
