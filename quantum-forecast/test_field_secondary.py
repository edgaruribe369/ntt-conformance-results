# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent field replay. Takes raw input folder and optional report directory."""
from bisect import bisect_right
from collections import Counter
from datetime import datetime
from fractions import Fraction
from hashlib import sha256
from itertools import accumulate
import json
from pathlib import Path
import sys

DIGEST = {
    'T12':'d8befbb1f489204a870be8e8aeb8aca3203d422d0f86f0a63870c70a84e567b8',
    'COW':'88ed99fac6122cc52b6d35c9b91e1d73e2cc1cd9996175c80b7eb824dbfc0dac'
}


def check(result,context):
    if not result:
        raise ArithmeticError(context)


def load(folder,label):
    raw=(folder/f'data_{label}.txt').read_bytes()
    check(sha256(raw).hexdigest()==DIGEST[label],label)
    stamps,rates=zip(*(line.split() for line in raw.decode().splitlines()))
    t=[int(datetime.strptime(stamp,'%Y-%m-%dT%H:%M:%S%z').timestamp()) for stamp in stamps]
    r=[Fraction(s)*10**9 for s in rates]
    check(all(x.denominator==1 for x in r),label)
    return t,list(map(int,r))


def planner(B,net,limit,tgt):
    inventory=B
    assignments=[]
    for delta,u,target in zip(net,limit,tgt,strict=True):
        x=inventory-delta
        after=min(B,x+u)
        if after<0:
            return None
        needed=max(0,min(target,after)-x)
        inventory=min(B,x+needed)
        assignments.append(needed)
    return assignments


def verify(folder,reports):
    scenarios=json.loads((reports/'replay.json').read_text())['results']
    guards=json.loads((reports/'guards.json').read_text())['rows']
    stats=Counter()
    for row,guard in zip(scenarios,guards,strict=True):
        key=[row[k] for k in ('trace','hold','eligible_pct')]
        label,hold,percent=key
        clock,rate=load(folder,label)
        dt=[b-a for a,b in zip(clock,clock[1:])]
        ends=clock[1:]
        normalized=[950000000 * d for d in dt]
        net=[x-d*v for x,d,v in zip(normalized,dt,rate[:-1] if hold=='earlier' else rate[1:])]
        u=[x*percent//100 for x in normalized]
        sums=list(accumulate([x-y for x,y in zip(net,u)]))
        reverse_peaks=list(accumulate(reversed(sums),max))
        full=[v-w for v,w in zip(reversed(reverse_peaks),sums)]
        B=row['fixed_B']
        base=planner(B,net,u,full)
        total=sum(base)
        check(guard[:5]==[*key,B,total] and total==row['independently_served'],key)
        check(sum(x>0 for x in base)==row['positive_slots'],key)
        check(sum(x>0 and r>0 for x,r in zip(base,full))==row['sensitive_slots'],key)
        # Construct each preview independently by slicing cumulative targets.
        def projected(h):
            return [max(sums[i:bisect_right(ends,t+h)])-sums[i] for i,t in enumerate(ends)]
        def certify(targets,b):
            return planner(b,net,u,targets) is not None and (b==0 or planner(b-1,net,u,targets) is None)
        check(certify(full,row['B0']),key)
        last=None
        for h,b in row['curve']:
            check(certify(projected(h),b),(key,h,b))
            stats['breakpoints']+=1
            if h:
                check(b<last and certify(projected(h-1),last),(key,h,b,last))
                stats['predecessors']+=1
            else:
                check(b==row['zero_preview'],key)
            last=b
        check(last==row['B0'],key)
        H=row['preview_seconds']
        check(planner(B,net,u,projected(H))==base,key)
        if H:
            check(planner(B,net,u,projected(H-1)) is None,key)
        for step,cap,amount,changed in row['rounding']:
            floor=[x-x%step for x in full]
            ceil=[x+(-x)%step for x in full]
            high=planner(B,net,u,ceil)
            check(certify(floor,cap),key)
            check(sum(high)==amount and sum(x!=y for x,y in zip(base,high))==changed,key)
            stats['rounding_pairs']+=1
        for mode in (0,1):
            def extra(m):
                targets=[x+m if mode==0 or x else 0 for x in full]
                return sum(planner(B,net,u,targets))-total
            check(extra(10**9)==guard[5+mode],key)
            edge=guard[7+mode]
            if edge is None:
                check(extra(B)==0,key)
            else:
                check(extra(edge)==0 and extra(edge+1)>0,key)
            stats['guard_boundaries']+=1
        stats['scenarios']+=1
    return stats


if __name__=='__main__':
    root=Path(__file__).resolve().parent
    if len(sys.argv)>2:
        root=Path(sys.argv[2])
    print(json.dumps(verify(Path(sys.argv[1]),root),indent=2))
