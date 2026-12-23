# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Compare the minimum full count with the minimum feasible serialization rate."""
from link_trace import requests
from field import read
from pace import earliest_expiry,threshold,place
from arrival import minimum
from sys import argv
import json
from pathlib import Path


def solve(rows,age,D,profile):
    t=[q.created-rows[0].created for q in rows]
    full,resume=profile
    fixed=earliest_expiry(t,age)
    high=threshold(t,age,D,full,resume,fixed)
    low=minimum(t,age,D,full,resume)
    def count(v):
        x=place(t,age,D,full,resume,v)
        return None if x is None else sum(x)
    a=low-1
    b=high
    while b-a>1:
        mid=(a+b)//2
        if count(mid)>sum(fixed):
            a=mid
        else:
            b=mid
    return dict(age_us=age,deadline_us=D,expiry=high,minimum_count=sum(fixed),
                rate_with_minimum_count=b,previous_rate_count=count(b-1),
                minimum_rate=low,full_count_at_minimum_rate=count(low))


if __name__=='__main__':
    p=read(Path(__file__).with_name('handshake.csv'))['pqauth']
    rows=requests(argv[1])
    print(json.dumps(solve(rows,1000000,50000,p),indent=2))
