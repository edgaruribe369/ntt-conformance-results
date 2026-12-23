# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Miss counts across all burst-bounded probe schedules in the sparse regime."""
import argparse
import json
from readout import archive, spans


def packing(intervals, window):
    # Half-open intervals of integer ticks in increasing order.
    next_tick = 0
    count = 0
    for a,b in intervals:
        first = max(a,next_tick)
        if first < b:
            q = 1+(b-1-first)//window
            count += q
            next_tick = first + q*window
    return count


def identify(total, bad, m, window, burst):
    if any(type(x)!=int or x<=0 for x in (total,window,burst)) or type(m)!=int or m<0:
        raise ValueError('invalid parameters')
    if m>burst*((total-1)//(2*window-1)+1):
        raise ValueError('outside the extension guarantee')
    complement = []
    last = 0
    for a,b in bad:
        if type(a)!=int or type(b)!=int or not last<=a<b<=total:
            raise ValueError('ordered disjoint intervals required')
        if last<a:
            complement.append((last,a))
        last = b
    if last<total:
        complement.append((last,total))
    return max(0,m-burst*packing(complement,window)),min(m,burst*packing(bad,window))


def experiment(requests):
    t0 = requests[0][0]
    total = requests[-1][1]-t0
    result = dict(n=len(requests),span_us=total,
                  active_us=sum(e-s for s,e in requests),cases=[])
    for L in [100_000,500_000,1_000_000,5_000_000,10_000_000,30_000_000]:
        bad = [(s-t0,e-t0-L) for s,e in requests if e-s>L]
        row = dict(deadline_us=L,slow_requests=len(bad),bad_us=sum(b-a for a,b in bad),
                   bounded=[dict(window_us=w,burst=b,attainable=identify(total,bad,300,w,b))
                            for w,b in ((2_500_000,1),(5_000_000,2),(10_000_000,4))])
        result['cases'].append(row)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('path')
    p.add_argument('--download',action='store_true')
    args=p.parse_args()
    with archive(args.path,args.download) as z:
        print(json.dumps({k:experiment(spans(z,k)) for k in
                          ['fidelity_vs_rate','full_state_tomography']},indent=2))
