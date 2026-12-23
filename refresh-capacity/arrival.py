# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Feasibility by last full job. Rates in kbit/s and job times in microseconds."""
from collections import deque


def fast(ts,age,D,full,resume,rate):
    # Caller verifies increasing releases, positive sizes, full > resume.
    w=8000*resume
    gap=8000*(full-resume)
    frontier=deque()
    base=0
    for i,t in enumerate(ts,1):
        base=max(base,t*rate-(i-1)*w)
        bound=(t+D)*rate-i*w
        if base>bound:
            return False
        # A full at i can follow any feasible prefix, even a now expired ticket.
        new=max(base,frontier[0][1] if frontier else base)+gap
        while frontier and frontier[0][0]<t-age:
            frontier.popleft()
        while frontier and frontier[-1][1]>bound:
            frontier.pop()
        if new<=bound:
            while frontier and frontier[-1][1]>=new:
                frontier.pop()
            frontier.append((t,new))
        if not frontier:
            return False
    return True


def minimum(ts,age,D,full,resume):
    from pace import check
    check(ts,age,D,full,resume)
    lo,hi=0,(8000*len(ts)*full+D-1)//D
    while hi-lo>1:
        mid=(lo+hi)//2
        if fast(ts,age,D,full,resume,mid):
            hi=mid
        else:
            lo=mid
    return hi
