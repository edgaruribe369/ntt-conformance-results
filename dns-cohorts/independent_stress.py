"""Cross-check DNS cache event counts from ordered arrivals and publication lookup."""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from bisect import bisect_left,bisect_right
from collections import Counter
import csv
from random import Random

def reference(cap,wait,jitter,seed):
    period=3540
    start,stop,horizon=90*period,120*period,121*period
    rng=Random(seed)
    # Reproduce the protocol including a consumed draw at index 0.
    schedule=[period*k+rng.randrange(jitter+1) for k in range(122)]
    schedule[0]=0
    arrival=[]
    for origin in range(3600):
        instant=origin
        while instant<horizon:
            if start<=instant<stop:
                arrival.append(instant)
            index=bisect_right(schedule,instant)-1
            left=7020-(instant-period*index)
            assert left>0
            post=wait if wait in (0,1) else rng.randrange(wait+1)
            instant+=min(left,cap)+post
    # Evaluate windows ending at each occupied second. All nonempty
    # windows can be shifted to end at an event without losing count.
    arrival.sort()
    high=Counter(arrival)
    best=max(bisect_right(arrival,t)-bisect_left(arrival,max(start,t-59))
             for t in high)
    return len(arrival),max(high.values()),best

def main():
    assert __debug__
    with open('sizes.csv') as f:
        r=csv.reader(f)
        next(r)
        rows=[tuple(map(int,row)) for row in r]
        # Uncompressed owner 17, class/type/TTL/RDLENGTH 10, A 4,
        # unsigned RRSIG prefix 18 plus signer's 17. DNSKEY prefix 4.
        assert rows==[(a,4+pub,35+31,sig,27+35+sig,27+35+sig+31)
                     for a,pub,sig in [(8,4+256,256),(18,1312,2420)]]
    with open('stress.csv') as f:
        r=csv.reader(f)
        next(r)
        rows=[tuple(map(int,row)) for row in r]
    expected={(c,w,j,s) for c in (3420,3540,3600) for w in (0,1,15,59,120,600)
              for j in (0,60) for s in range(1 if j==0 and w<2 else 5)}
    assert len(rows)==len(expected) and {x[:4] for x in rows}==expected
    for row in rows:
        assert row[4:]==reference(*row[:4]),row
    print(len(rows),'ordered-event replays and both size calculations passed')

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    main()
