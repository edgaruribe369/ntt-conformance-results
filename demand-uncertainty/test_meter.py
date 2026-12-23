# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent enumeration and witness checks for cumulative demand bounds."""
from itertools import product, accumulate
from random import Random
import json
from meter import reserve_range, witness as target_path


def paths(caps):
    return [tuple(accumulate(d, initial=0)) for d in product(*(range(c+1) for c in caps))]


def direct(x,supply):
    return max(x[j]-x[i]-sum(supply[i:j])
               for j in range(len(x)) for i in range(j+1))


def check(caps, lower, upper, valid, supply):
    try:
        out = reserve_range(supply,caps,lower,upper)
    except ValueError:
        if valid:
            raise
        return
    if not valid:
        raise ArithmeticError('accepted inconsistent bounds')
    possible = [direct(x,supply) for x in valid]
    for target in set(possible):
        path=tuple(target_path(supply,caps,lower,upper,target))
        if path not in valid or direct(path,supply)!=target:
            raise ArithmeticError('missing intermediate witness')
    if len(set(possible)) != max(possible)-min(possible)+1:
        raise ArithmeticError("gap in attainable integer reserves")
    for value,witness,fn in [('minimum','min_path',min),('maximum','max_path',max)]:
        x = tuple(out[witness])
        if not (x in valid and direct(x,supply)==out[value]==fn(possible)):
            raise ArithmeticError((supply,caps,lower,upper,possible,out))
    i,j = out['critical_interval']
    x = out['max_path']
    if not 0 <= i <= j <= len(caps) or x[j]-x[i]-sum(supply[i:j]) != out['maximum']:
        raise ArithmeticError('wrong critical interval')


def exhaustive():
    intervals = [(i,j) for i in range(4) for j in range(i,4)]
    counts = [0,0]
    for n in range(4):
        for caps in product(range(3),repeat=n):
            schedules = paths(caps)
            for bands in product(intervals,repeat=n):
                lower = [0]+[l for l,u in bands]
                upper = [0]+[u for l,u in bands]
                valid = [x for x in schedules if all(l <= v <= u for l,v,u in zip(lower,x,upper))]
                for supply in product((0,2),repeat=n):
                    check(caps,lower,upper,valid,supply)
                    counts[int(bool(valid))] += 1
    return counts


def seeded():
    rng = Random(917)
    counts = [0,0]
    for _ in range(2000):
        n = rng.randint(1,7)
        caps = [rng.randrange(4) for _ in range(n)]
        supply = [rng.randrange(5) for _ in range(n)]
        schedules = paths(caps)
        seed = rng.choice(schedules)
        lower = [0]+[max(0,x-rng.randrange(5)) for x in seed[1:]]
        upper = [0]+[x+rng.randrange(5) for x in seed[1:]]
        if rng.randrange(4)==0:
            lower[-1]=upper[-1]=rng.randrange(2+sum(caps))
        valid = [x for x in schedules if all(l <= v <= u for l,v,u in zip(lower,x,upper))]
        check(caps,lower,upper,valid,supply)
        counts[int(bool(valid))] += 1
    return counts


if __name__ == '__main__':
    print(json.dumps({'columns':['infeasible','feasible'],
                      'exhaustive':exhaustive(),'seeded':seeded()},indent=2))
