# SPDX-License-Identifier: MIT
from fractions import Fraction as F
from itertools import product
import random
import numpy as np
from planner import optimal,check,per_profile,baselines
from oracles import direct,observable,observable_upper

def main():
    rng=random.Random(20261224); checks=0; targets=0; obs=0
    samples=[list(map(list,rows)) for rows in product(
      [v for v in product((0,1),repeat=3) if any(v)],repeat=3)]
    samples.extend([[rng.choices([0,1],k=m) for i in range(n)]
      for n,m in ((rng.randint(1,7),rng.randint(1,9)) for _ in range(100))])
    for a in samples:
        for e in (F(1),F(2),F(7,2),F(10)):
            s,q,cert=optimal(a,e)
            assert min(check(a,e,q))==s
            assert abs(float(s)-direct(a,float(e)))<1e-8
            assert all(v<=s for v in baselines(a,e))
            checks+=1
        if rng.random()<.5:
            e=rng.choice([1.,2.,5.])
            t=[rng.randrange(11)/10 for _ in a]
            x=per_profile(a,e,t); y=direct(a,e,t)
            assert (x is None)==(y is None)
            targets+=1
    for n in range(2,8):
        a=(1-np.eye(n,dtype=int))
        for e in (1.,2.,9.):
            for delta in (0.,.01,.05,.2,.5,1.):
                v=observable(a,e,delta)
                assert abs(v-min(1.,(n-1)*delta))<1e-8
                obs+=1
    for _ in range(60):
        n,m=rng.randint(2,6),rng.randint(1,7)
        a=np.array([rng.choices([0,1],k=m) for i in range(n)])
        for delta in (0.,.05,.2):
            v=observable(a,2.,delta)
            b=min(observable_upper(a,i,delta) for i in range(n))
            assert v<=b+1e-8
            if delta==0:assert abs(v-int(a.all(axis=0).any()))<1e-8
            obs+=1
    print(f'{checks} exact-vs-direct uniform LP comparisons')
    print(f'{targets} heterogeneous target feasibility comparisons')
    print(f'{obs} full-transcript LP tests')
if __name__=="__main__":main()
