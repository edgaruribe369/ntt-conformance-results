# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Direct enumeration of bitmaps and segment capacities, independent of the scan."""
from itertools import product
from random import Random
from pace import place,threshold
from arrival import fast,minimum
import json


def oracle(t,A,D,F,R):
    output=[]
    for bits in product(range(2),repeat=len(t)):
        if not all(any(bits[i] and t[i]>=t[j]-A for i in range(j+1)) for j in range(len(t))):
            continue
        required=0
        for i in range(len(t)):
            work=0
            for j in range(i,len(t)):
                work+=8000*(F if bits[j] else R)
                window=t[j]+D-t[i]
                required=max(required,(work+window-1)//window)
        output.append((required,sum(bits),bits))
    return output


def test(t,A,D,F,R):
    data=oracle(t,A,D,F,R)
    want=min(data)[0]
    if threshold(t,A,D,F,R)!=want or minimum(t,A,D,F,R)!=want:
        raise ArithmeticError((t,A,D,F,R,want))
    rates={b-x for b,k,plan in data for x in (0,1)}
    for r in sorted(rates):
        got=place(t,A,D,F,R,r)
        if (got is not None)!=fast(t,A,D,F,R,r): raise ArithmeticError("fast")
        feasible=[(k,bits) for b,k,bits in data if b<=r]
        if feasible:
            if (not got or (sum(got),tuple(got)) not in feasible
                    or sum(got)!=min(feasible)[0]):
                raise ArithmeticError((t,A,D,F,R,r,got,feasible))
        elif got is not None:
            raise ArithmeticError('false feasibility')
    return len(rates)


def all_cases():
    cases=probes=0
    for n in range(1,6):
        for gaps in product((1,3),repeat=n-1):
            t=[0]+[sum(gaps[:i]) for i in range(1,n)]
            for A,D,(F,R) in product(range(7),range(1,6),[(2,1),(7,3),(9,1)]):
                probes+=test(t,A,D,F,R)
                cases+=1
    rand=Random(3309)
    for _ in range(1500):
        t=sorted(rand.sample(range(1000),rand.randrange(1,10)))
        A=rand.randrange(1000)
        D=rand.randrange(1,1500)
        R=rand.randrange(1,5000)
        F=rand.randrange(R+1,20000)
        probes+=test(t,A,D,F,R)
    return dict(exhaustive=cases,seeded=1500,capacity_checks=probes)


if __name__=='__main__':
    print(json.dumps(all_cases(),indent=2))
