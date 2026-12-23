# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent extremization over all feasible paths of each meter."""
from itertools import product,accumulate
from random import Random
import json
from joint import joint


def choices(meter):
    caps,lo,hi = meter
    candidates = [list(accumulate(x,initial=0)) for x in product(*(range(u+1) for u in caps))]
    return [path for path in candidates if all(l<=v<=h for l,v,h in zip(lo,path,hi))]


def check(d,s):
    demands,supplies = choices(d),choices(s)
    if not demands or not supplies:
        try:
            joint(d,s)
        except ValueError:
            return 0
        raise ValueError('accepted infeasible meter')
    v,(i,j),x,y = joint(d,s)
    if x not in demands or y not in supplies or (x[j]-x[i])-(y[j]-y[i])!=v:
        raise ValueError('witness')
    n = len(d[0])
    expected = max(max(c[r]-c[l] for c in demands) - min(t[r]-t[l] for t in supplies)
                   for r in range(n+1) for l in range(r+1))
    if v!=expected:
        raise ValueError((v,expected,d,s))
    return 1


def tests():
    counts = [0,0]
    bands = [(i,j) for i in range(3) for j in range(i,3)]
    for n in range(3):
        specs = [(c,[0]+[x[0] for x in bounds],[0]+[x[1] for x in bounds])
                 for c in product((0,1),repeat=n) for bounds in product(bands,repeat=n)]
        for d,s in product(specs,repeat=2):
            counts[check(d,s)] += 1
    rng=Random(917)
    seeded=[0,0]
    def draw(n):
        c=[rng.randint(0,2) for _ in range(n)]
        path=list(accumulate([rng.randint(0,v) for v in c],initial=0))
        lo=[0]+[max(0,v-rng.randrange(3)) for v in path[1:]]
        hi=[0]+[v+rng.randrange(3) for v in path[1:]]
        return c,lo,hi
    for _ in range(3000):
        n=rng.randint(1,8)
        seeded[check(draw(n),draw(n))]+=1
    return dict(columns=['infeasible','feasible'],exhaustive=counts,seeded=seeded)


if __name__=='__main__':
    print(json.dumps(tests(),indent=2))
