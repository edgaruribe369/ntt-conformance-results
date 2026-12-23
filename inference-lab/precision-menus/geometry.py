# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Tests for the private precision menu theorem. No external data or network."""
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement
from math import comb
import json

def require(ok,msg):
    if not ok:
        raise ArithmeticError(msg)

def pair_bound(r):
    return min((F(k)+(r+1-2*k)*F(comb(2*r-k,r),comb(2*r,r)),k)
               for k in range(1,(r+1)//2+1))

def brute(r):
    # A menu is a nonzero bitmask, a demand is an r-subset.
    masks=range(1,1<<(2*r))
    demands=[a for a in masks if a.bit_count()==r]
    best=2*r*len(demands)
    count=0
    for a,b in combinations_with_replacement(masks,2):
        count+=1
        if a.bit_count()>b.bit_count():
            a,b=b,a
        cost=0
        for row in demands:
            if row&a: cost+=a.bit_count()
            elif row&b: cost+=b.bit_count()
            else: break
        else:
            best=min(best,cost)
    return F(best,len(demands)),count

def half_subsets():
    data=[]
    pairs=0
    for r in range(1,129):
        cost,k=pair_bound(r)
        if r<=4:
            opt,n=brute(r)
            pairs+=n
            require(opt==cost,"pair formula disagrees with exhaustive assignment")
        # Allow every size pair, including pairs with large overlapping menus.
        direct=min(F(a)+(b-a)*F(comb(2*r-a,r),comb(2*r,r))
                   for a in range(1,2*r+1)
                   for b in [max(a,r+1-a)])
        require(direct==cost and 2*cost<=r+2,"size or mixture bound")
        if r & (r-1)==0:
            data.append(dict(methods=2*r,small=k,large=r+1-k,
                             retained=str(cost),tv=str((1+cost)/2)))
    return dict(size_checks=128,explicit_pairs=pairs,table=data)

def systematic():
    # All nonempty consecutive intervals, including atoms exceeding unit length.
    from itertools import product
    cases=events=0
    for n in range(1,6):
        for x in product((0,1,3,4,6),repeat=n):
            if sum(x)<4: continue
            hits=[]
            for shift in range(4):
                marks=[]
                prev=0
                for i,amount in enumerate(x):
                    marks += [i for k in range(prev,prev+amount) if k%4==shift]
                    prev+=amount
                require(len(marks) in (sum(x)//4,(sum(x)+3)//4),"lattice count")
                hits.append(set(marks))
            for i in range(n):
                for j in range(i+1,n+1):
                    miss=sum(not h.intersection(range(i,j)) for h in hits)
                    require(miss==max(0,4-sum(x[i:j])),"interval identity")
                    events+=1
            cases+=1
    return dict(vectors=cases,intervals=events)

def consecutive_lp():
    """Compare the portfolio interpolation to an untrimmed TV program."""
    from verify import direct
    from random import Random
    rand=Random(20261222)
    tests=feasible=0
    for n in range(2,8):
        # Increasing menu prices 1,...,n. direct() uses len(label) as price.
        menus=['x'*j for j in range(1,n+1)]
        for case in range(10):
            rows=[]
            for i in range(n):
                if not case%2: a,b=i,n
                else:
                    a=rand.randrange(n)
                    b=rand.randrange(a+1,n+1)
                rows.append(menus[a:b])
            opt={}
            for k in range(1,n+1):
                costs=[sum(min(len(s) for s in parts) for parts in cover)
                       for t in combinations(menus,k)
                       if all(cover:=[set(t).intersection(row) for row in rows])]
                if costs:
                    opt[k]=F(min(costs),n)
            base=F(sum(len(row[0]) for row in rows),n)
            for eps in [F(0),F(1,4),F(1,2),F(3,5),F(2,3),F(3,4),F(5,6)]:
                B=1/(1-eps)
                k=int(B)
                u=B-k
                if min(k,n) not in opt: continue
                want=eps*base+(1-eps)*((1-u)*opt[min(k,n)]+u*opt[min(k+1,n)])
                got=direct(menus,rows,eps)
                require(abs(float(want)-got)<1e-8,"interpolation vs unrestricted TV")
                feasible+=1
            tests+=1
    return dict(instances=tests,feasible_programs=feasible)

if __name__=='__main__':
    print(json.dumps(dict(half=half_subsets(),rounding=systematic(),
                          portfolios=consecutive_lp()),indent=2))
