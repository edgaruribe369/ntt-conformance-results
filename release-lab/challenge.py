# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Post-hoc three-way comparison on fixed, read-only synthetic inputs."""
from itertools import permutations
import argparse
import json
import mmap
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

from benchmark import vector, generate, pins, timed, sha256
from release_gate import measure, layout, check, assess


def mapped(root, scope):
    # Only for this controlled benchmark. The buffers must be immutable throughout
    # hashing AND scoring. A read-only mapping alone cannot constrain other writers.
    sizes = layout(root,scope)
    with (root/"reference.u32").open("rb") as a,(root/"candidate.u32").open("rb") as b:
        with mmap.mmap(a.fileno(),0,access=mmap.ACCESS_READ) as x, \
                mmap.mmap(b.fileno(),0,access=mmap.ACCESS_READ) as y:
            check(len(x)==len(y)==4*sum(sizes))
            check(sha256(x).hexdigest()==scope["reference"] and
                  sha256(y).hexdigest()==scope["candidate"])
            return vector(x,y,sizes)


def race(parent,blocks):
    with TemporaryDirectory(dir=parent) as tmp:
        path = Path(tmp)/"input"
        spec = generate(path,blocks)
        scope = pins(path)
        opts = dict(mapped=lambda:mapped(path,scope),
                    serial=lambda:measure(path,scope),
                    worker=lambda:measure(path,scope,parallel=True))
        profile = opts["serial"]()
        for fn in opts.values():
            check(fn()==profile)
        rows = []
        for order in permutations(opts):
            row = {}
            for method in order:
                row[method], outcome = timed(opts[method])
                check(outcome==profile)
            rows.append(row)
        med = {k:median(r[k] for r in rows) for k in opts}
        ratios = {k:median(r[k]/r["worker"] for r in rows) for k in ("serial","mapped")}
        wins = {k:sum(r["worker"]<r[k] for r in rows) for k in ("serial","mapped")}
        return dict(size=spec,verified=assess(profile),samples_ns=rows,medians_ns=med,
                    median_baseline_over_worker=ratios,worker_faster=wins)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--temp",type=Path)
    ap.add_argument("--blocks",type=int,nargs="+",default=[64])
    args=ap.parse_args()
    check(all(1<=n<=1024 for n in args.blocks))
    print(json.dumps([race(args.temp,n) for n in args.blocks],indent=2))
