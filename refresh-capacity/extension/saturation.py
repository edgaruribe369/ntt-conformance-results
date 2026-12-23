# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""A short upper and lower witness independent of the adaptive minimax solver."""
import itertools
import json
import sys
from replay import profiles
from second import ARCHIVE,clock
from hashlib import sha256
from zipfile import ZipFile
from pathlib import Path


def stress(t,s,d,a,z):
    f,r,h = s
    def replay(c, work):
        end = 0
        for x,w in zip(t,work):
            end = max(end,x*c)+8000*w
            if end>(x+d)*c:
                return False
        return True
    # a,z is a one-based closed interval
    m = z-a+1
    width = t[z-1]+d-t[a-1]
    critical = (8000*m*f+width-1)//width
    all_full = [f]*len(t)
    assert replay(critical,all_full) and not replay(critical-1,all_full)
    assert t[z-1]-t[a-2] <= 1_000_000
    choices = [x for x in itertools.product((r,h),repeat=m) if x.count(h)<m]
    # Compare every one of bitmap with at least one successful resumption.
    def feasible(c):
        work = all_full[:]
        for option in choices:
            work[a-1:z] = option
            if not replay(c, work):
                return False
        return True
    lo,hi = 0,critical-1
    assert feasible(hi)
    while hi-lo>1:
        v = (lo+hi)//2
        if feasible(v):
            hi = v
        else:
            lo = v
    assert not feasible(hi-1)
    return dict(first=a,last=z,window_us=width,full_kbps=critical,
                fixed_m_minus_one_declines_kbps=hi, max_offer_age_us=t[z-1]-t[a-2],
                checked_outcomes=len(choices),saturation_declines=m)


if __name__=='__main__':
    path=Path(sys.argv[1])
    if sha256(path.read_bytes()).hexdigest()!=ARCHIVE:
        raise ValueError('unexpected archive')
    out={}
    with ZipFile(path) as z:
        for name,first,last in [('sweep',10362,10368),('tomography',2758,2761)]:
            t=clock(z,name)
            out[name]={k:stress(t,s,50_000,first,last) for k,s in profiles()}
    print(json.dumps(out,indent=2))
