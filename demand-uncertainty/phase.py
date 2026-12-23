# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Change the phase of the bin edges, retaining fixed report boundaries."""
import argparse
import json
from bisect import bisect_left
from pathlib import Path
from cambridge import reconstruct
from study import grid, cumul


def check(dt,served):
    t,d=cumul(dt),cumul(served)
    anchors=grid(dt,3840)
    results=[]
    for sec in [15,30,60,120,240]:
        valid=[]
        interior=[]
        for shift in range(sec):
            bad=inner=0
            for x,y in zip(anchors,anchors[1:]):
                first=t[x]+(shift or sec)
                slots=range(first,t[y],sec)
                indices=sorted({x,y}|{bisect_left(t,s) for s in slots})
                for a,b in zip(indices,indices[1:]):
                    if 10*(d[b]-d[a])*(t[y]-t[x])>11*(d[y]-d[x])*(t[b]-t[a]):
                        bad+=1
                        inner+=a!=x and b!=y
            if not bad:
                valid.append(shift)
            if not inner:
                interior.append(shift)
        results.append(dict(period=sec,passing=len(valid),passing_without_edges=len(interior),
                            valid_offsets=valid))
    return results


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    dt,s,d,_=reconstruct(p.parse_args().folder)
    print(json.dumps(check(dt,d),indent=2))
