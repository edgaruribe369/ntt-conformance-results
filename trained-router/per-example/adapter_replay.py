# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Recompute conditional counts from pre-existing per-text adapter scores."""
import argparse
import json
from pathlib import Path
import sys
from segments import ROOT, score

sys.path.insert(0, str(ROOT / "fair-report"))
from analyze import inputs, REVISION, LOUD, NEAR, FP


def replay(path):
    _, records = inputs(path)
    methods = {}
    for method in (NEAR, LOUD, FP):
        pairs = []
        for (base, adapter), r in sorted(records.items()):
            measures = score(((int(t[3]), r["positions"]) for t in r["texts"][method]), 96*192)
            pairs.append(dict(base=base, adapter=adapter, **measures))
        counts = {k:sum(r[k] for r in pairs) for k in
                  ("trials", "examples", "disagreements", "examples_changed", "examples_below")}
        methods[method] = dict(**counts, overall_passes=sum(r["overall"]=="MEETS" for r in pairs),
                                every_example_passes=sum(r["every_example"]=="MEETS" for r in pairs),
                                pair_results=pairs)
    return dict(revision=REVISION, minimum_ppm=990000, methods=methods)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("checkout",type=Path)
    print(json.dumps(replay(p.parse_args().checkout),indent=2,allow_nan=False))
