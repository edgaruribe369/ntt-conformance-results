# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Cross-check plans and compare paired batch times on the seven public files."""
import argparse
import gc
import json
import platform
from pathlib import Path
from statistics import median
from time import perf_counter_ns, process_time_ns
from adaptive import choose_adaptive, WIDTH_LIMIT, _plan
from scan_ablation import choose_fused
from fast_cost import choose_fast
from reserve import choose, reserve
from field import inputs, batches

METHODS = [choose, choose_fast, choose_fused, choose_adaptive]
NAMES = [f.__name__ for f in METHODS]


def crosscheck(group):
    rows = []
    for spec,job in group:
        parts,limit,prices = job
        values = []
        for f in METHODS:
            cost,chosen = f(*job)
            if chosen != sorted(set(chosen)) or any(j<1 or j>len(parts) for j in chosen):
                raise ValueError('indices')
            if reserve(parts,chosen)>limit or cost != (len(chosen) if prices is None
                                                      else sum(prices[j-1] for j in chosen)):
                raise ValueError('invalid witness')
            values.append(cost)
        trace = []
        _plan(*job,WIDTH_LIMIT,trace)
        if len(set(values))!=1:
            raise ValueError(('disagreement',spec,values))
        rows.append([spec,len(parts),limit,reserve(parts),cost,max(trace)])
    return rows


def batch_time(method, jobs, loops):
    gc.collect()
    start = perf_counter_ns()
    cpu = process_time_ns()
    for _ in range(loops):
        for job in jobs:
            method(*job)
    cpu = process_time_ns() - cpu
    wall = perf_counter_ns() - start
    return [round(v/loops/1e6,6) for v in (wall,cpu)]


def measure(groups,reps):
    results = {}
    for name,group in groups.items():
        print('Timing',name,flush=True)
        jobs = [job for _,job in group]
        loops = {'baseline':8,'clavis3':8}.get(name,1)
        for f in METHODS:
            batch_time(f,jobs,1)
        samples = {n:[] for n in NAMES}
        # Balanced four-treatment design. All directed neighboring pairs occur once per cycle.
        for iteration in range(reps):
            for index in (0,1,3,2):
                f = METHODS[(iteration+index)%4]
                samples[f.__name__].append(batch_time(f,jobs,loops))
        med = {n:[round(median(cols),6) for cols in zip(*sample)] for n,sample in samples.items()}
        results[name] = dict(jobs=len(group),loops=loops,median_ms=med,samples_ms=samples)
    return results


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('--timing',type=Path,help='write new local timing record')
    p.add_argument('--checks',type=Path,required=True)
    p.add_argument('--reps',type=int,default=12)
    opt = p.parse_args()
    if opt.reps<4 or opt.reps%4:
        p.error('reps must be a positive multiple of four')
    jobs = batches(inputs(opt.folder))
    checks = {}
    for key, group in jobs.items():
        print('Checking',key,flush=True)
        checks[key] = crosscheck(group)
    report = dict(methods=NAMES,width_limit=WIDTH_LIMIT,
                  columns=['spec','blocks','limit','coarse','optimal_cost','peak_width_through_fallback'],
                  spec='Original job index or [load, block width, limit percent, pricing]',
                  checks=checks)
    opt.checks.write_text(json.dumps(report,separators=(',',':'))+'\n')
    if opt.timing:
        out = dict(runtime=[platform.python_implementation(),platform.python_version(),
                            platform.system(),platform.machine()],
                   reps=opt.reps,gc=gc.isenabled(),metrics=['wall_ms','process_cpu_ms'],
                   order='(0,1,3,2) plus repeat index mod 4',methods=NAMES,
                   batches=measure(jobs,opt.reps))
        opt.timing.write_text(json.dumps(out,indent=2)+'\n')
