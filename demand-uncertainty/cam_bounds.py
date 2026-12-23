# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent block endpoint and concentration bounds, Cambridge inventory."""
import argparse
import json
from pathlib import Path
from cambridge import reconstruct


def scan(dt, arrivals, served, width):
    # Endpoints have identical cumulative deficits under every admissible schedule.
    level = peak = trough = 0
    totals = []
    invalid_blocks = invalid_intervals = 0
    for i in range(0,len(dt),width):
        t = dt[i:i+width]
        a = arrivals[i:i+width]
        y = served[i:i+width]
        elapsed = sum(t)
        jobs = sum(y)
        totals.append(jobs)
        level += sum(a) - jobs
        peak = max(peak,level)
        trough = max(trough,peak-level)
        bad = sum(10*elapsed*z>11*jobs*span for z,span in zip(y,t))
        invalid_blocks += int(bad>0)
        invalid_intervals += bad
    largest_two=sum(sorted(totals)[-2:])
    return dict(width=width,blocks=len(totals),positive_blocks=sum(t>0 for t in totals),
                peak_violating_blocks=invalid_blocks,peak_violating_intervals=invalid_intervals,
                boundary_drawdown=trough,max_block_total=max(totals),
                two_largest_totals_sum=largest_two,
                upper_ratio_at_110=round(1+largest_two/(11*trough),8) if trough else None,
                upper_ratio_without_peak=round(1+largest_two/trough,8) if trough else None)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    a=p.parse_args()
    dt,s,y,_=reconstruct(a.folder)
    print(json.dumps([scan(dt,s,y,w) for w in (8,64,256)],indent=2))
