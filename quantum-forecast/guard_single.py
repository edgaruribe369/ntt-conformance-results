# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Linear upper error tolerance for a single target changed in one slot."""
from random import Random
from test_secondary import f, policy, require


def single(jobs,B):
    b0,full=f.capacity(jobs)
    if B<b0:
        raise ValueError('capacity')
    r=full[1:]
    x=f.run(jobs,B,r)
    stock=[B]
    for (s,d,_),v in zip(jobs,x):
        stock.append(min(B,stock[-1]+s-d+v))
    margins=[None]*len(jobs)
    w=0
    for i in reversed(range(len(jobs))):
        # w is the maximum harmless excess in stock[i+1].
        if stock[i+1]+w < B and x[i]+w < jobs[i][2]:
            margins[i]=stock[i+1]+w-r[i]
        w=min(B-stock[i],x[i]+w)
    return margins


def test():
    random=Random(2587)
    count=0
    for _ in range(1000):
        jobs=[]
        for i in range(random.randrange(1,11)):
            d=random.randrange(6)
            jobs.append((random.randrange(6),d,random.randrange(d+1)))
        b0,full=f.capacity(jobs)
        r=full[1:]
        B=b0+random.randrange(6)
        base=sum(policy(jobs,B,r))
        for i,m in enumerate(single(jobs,B)):
            for h in range(B+2):
                t=r[:]
                t[i]+=h
                same=sum(policy(jobs,B,t))==base
                require(same==(m is None or h<=m),(jobs,B,i,h,m))
                count+=1
    return count


if __name__=='__main__':
    print(test())
