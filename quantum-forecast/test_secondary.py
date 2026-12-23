# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Second oracle for the capped planner. No network or third-party packages."""
from pathlib import Path
from collections import Counter
from random import Random
from itertools import product, accumulate
import json
import sys

HERE = Path(__file__).resolve().parent
if not (HERE / 'frontier.py').exists():
    sys.path.insert(0, str(HERE.parent / 'planner'))
import frontier as f
import guards


def require(test, sample):
    if not test:
        raise ArithmeticError(sample)


def enumerate_choices(jobs, capacity):
    # Exhaustive state graph. Keep the cheapest and then lexicographically
    # earliest plan arriving at each possible physical inventory.
    table = {capacity:(0,())}
    for s,d,u in jobs:
        new = {}
        for stock,(volume,history) in table.items():
            for x in range(u+1):
                finish = min(capacity,stock+s+x-d)
                if finish>=0:
                    item = (volume+x,history+(x,))
                    new[finish] = min(item,new.get(finish,item))
        table = new
    return min(table.values()) if table else None


def policy(jobs, capacity, targets, small=True):
    here = capacity
    out = []
    for (s,d,u),target in zip(jobs,targets,strict=True):
        if small:
            # Minimize residual shortfall to the requested target at
            # physically available inventory, then minimize alternative use.
            x = min(range(u+1),key=lambda choice:
                    (max(0,target-min(capacity,here+s-d+choice)),choice))
        else:
            x = max(0,min(target,capacity,here+s-d+u)-(here+s-d))
        here = min(capacity,here+s-d+x)
        if here<0:
            return None
        out.append(x)
    return out


def preview_oracle(stream, ends, h):
    # Independent suffix sums from scratch, using each admissible future end.
    full = list(accumulate([d-s-u for s,d,u in stream]))
    return [max(full[j]-full[i] for j in range(i,len(ends)) if ends[j]<=t+h)
            for i,t in enumerate(ends)]


def trial(jobs,ends,counts,random):
    upper = sum(d for s,d,u in jobs)
    all_caps = range(upper+1)
    candidates = [enumerate_choices(jobs,b) for b in all_caps]
    counts["dynamic_programs"]+=upper+1
    b0 = next(b for b in all_caps if candidates[b] is not None)
    R = preview_oracle(jobs, ends, ends[-1]-ends[0])
    full,c,floors,spans = f.thresholds(jobs,ends)
    require((full,c)==(b0,R), (jobs,ends,b0,R))
    for b in range(b0,upper+1):
        actual = f.run(jobs,b,R)
        volume,assignment = candidates[b]
        require(tuple(actual)==assignment and sum(actual)==volume, (jobs,b,R,assignment))
        require([b<k for k in floors]==[x>0 for x in actual], (jobs,b))
        counts["optimal_plans"]+=1
    # Directly compare every target vector in a sampled upward box.
    b=random.randint(b0,upper+1)
    for restrict in (False,True):
        pool = [v if v or not restrict else None for v in R]
        def shifted(m):
            return [0 if x is None else x+m for x in pool]
        base = sum(policy(jobs,b,R))
        stop = next((m for m in range(1,b+3) if sum(policy(jobs,b,shifted(m)))>base),None)
        free = guards.largest_free_increment(jobs,b,R,restrict)
        require(free==(None if stop is None else stop-1),(jobs,b,R,free,stop))
        counts["guard_searches"]+=1
        m=random.choice([1,b+1,2*b+1])
        corners=[(x,) if x==y else (x,y) for x,y in zip(R,shifted(m))]
        costs=[sum(policy(jobs,b,t)) for t in product(*corners)]
        require(max(costs)==sum(f.run(jobs,b,shifted(m))), (b, R, costs))
        counts["upper_corners"]+=len(costs)
    # Deliberately include large overestimates as well as lower targets.
    for targets in ([random.randrange(x+1) for x in R],
                    [random.randrange(2*upper+4) for _ in R]):
        feasible = next(b for b in all_caps if policy(jobs,b,targets) is not None)
        require(feasible==f.capacity(jobs,targets)[0], (jobs,targets))
        if all(x<=r for x,r in zip(targets,R)):
            require(feasible==f.one_sided_capacity(full,floors,R,targets),(jobs,targets))
            counts["lower_targets"]+=1
        counts["arbitrary_targets"]+=1
    # Every point at which the time preview can change, plus pre-boundaries.
    hs=sorted({z for t in ends for w in ends if w>=t for z in (w-t,w-t-1) if z>=0})
    frontier=[]
    for h in hs:
        trial_targets=preview_oracle(jobs,ends,h)
        capacity=next(b for b in all_caps if policy(jobs,b,trial_targets) is not None)
        require(trial_targets==f.preview(jobs,ends,h),(jobs,ends,h))
        if not frontier or frontier[-1][1]!=capacity:
            frontier.append((h,capacity))
        counts["preview_boundaries"]+=1
    require(frontier==f.frontier(full,floors,spans),(jobs,ends,frontier))
    counts["curves"]+=1


def test():
    require(guards.largest_free_increment([(5,1,1)],1,[0],False) is None,'target saturation')
    require(f.run([(1,1,1)],0,[100])==[0],'zero storage')
    require(f.run([(5,1,1)],1,[10**50])==[0],'unbounded target')
    random=Random(441102)
    counts=Counter()
    for _ in range(1500):
        length=random.randint(1,7)
        jobs=[]
        for i in range(length):
            d=random.randrange(6)
            jobs.append((random.randrange(6),d,random.randrange(d+1)))
        intervals=[random.choice([1,3,5,7,10**20]) for _ in jobs]
        ends=list(accumulate(intervals))
        trial(jobs,ends,counts,random)
    return dict(seed=441102, counts=counts)


if __name__ == '__main__':
    print(json.dumps(test(),indent=2))
