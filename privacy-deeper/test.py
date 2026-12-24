# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent enumeration, exact formula, and property tests."""
from itertools import combinations
import random
from fractions import Fraction as F
from planner import *

def equal(a,b,what):
    assert a["exact"] is not None and b["exact"] is not None,(what,a,b)
    assert F(a["exact"])==F(b["exact"]),(what,a,b)

def audit(mechanism,n,services,scopes,budget,e,score):
    marginal=defaultdict(F)
    for i,law in enumerate(mechanism):
        success=F(0);total=F(0)
        for plan,mass in law:
            q=F(mass);assert q>0;total+=q
            if plan is not None:
                assert sum(services[t][j][1] for t,j in enumerate(plan))<=budget
                if all((services[t][j][0]>>i)&1 for t,j in enumerate(plan)):
                    success+=q
            for sid,scope in enumerate(scopes):
                event=None if plan is None else tuple(plan[t] for t in scope)
                marginal[i,sid,event]+=q
        assert total==1 and success>=F(score)
    for _,sid,event in list(marginal):
        v=[marginal[i,sid,event] for i in range(n)]
        assert max(v)<=e*min(v)

def pair_bound(h,e):
    e=F(e)
    k=min(range(h+1),key=lambda k:(h-k)*(h-k-1)-e*k*(h-k))
    f=F((h-k)*(h-k-1)-e*k*(h-k),h*(h-1))
    return -f/(1-f),k

def hypercube(h):
    n=2**h
    services=[[(sum(1<<x for x in range(n) if x>>j&1==b),1) for b in (0,1)] for j in range(h)]
    return n,services

def main():
    R=random.Random(604672)
    counts=dict(flow_direct=0,mechanism_audit=0,dominance=0,nesting=0,hard_cap=0,full_joint=0,
                tree_exact=0,exchangeable_direct=0,exchangeable_direct_numeric=0,perfect_pair=0,finite_pair=0)
    for rep in range(30):
        n=R.randrange(2,6);h=R.randrange(2,6)
        services=[[(R.randrange(0,1<<n),R.randrange(1,4)) for _ in range(R.randrange(2,4))]
                  for _ in range(h)]
        e=R.choice((F(1),F(2),F(5,2),F(4)));cap=R.randrange(h,3*h+1)
        scopes=tuple(sorted(set(tuple(sorted(R.sample(range(h),R.randrange(1,min(3,h)+1))))
                                for _ in range(2*h))))
        a=direct(n,services,scopes,cap,e); b=flow(n,services,scopes,cap,e,return_mechanism=True)
        equal(a,b,("direct",rep));counts["flow_direct"]+=1
        audit(b["mechanism"],n,services,scopes,cap,e,b["exact"]);counts["mechanism_audit"]+=1
        equal(b,flow(n,prune(services),scopes,cap,e),("dominance",rep));counts["dominance"]+=1
        v=F(b["exact"])
        assert F(flow(n,services,scopes,cap+1,e)["exact"])>=v;counts["hard_cap"]+=1
        full=direct(n,services,(tuple(range(h)),),cap,e)
        equal(full,full_cover(n,services,cap,e),("joint",rep));counts["full_joint"]+=1
        assert F(full["exact"])<=v;counts["nesting"]+=1
    equal(flow(2,[[(3,2)]]*3,windows(3,2),5,4),{"exact":"0"},"empty DAG")
    for h in range(2,6):
        n,s=hypercube(h)
        for e in (1,F(5,2),4):
            for w in range(1,min(h,3)+1):
                tree=flow(n,s,windows(h,w),h,e)
                p=F(e)/(e+2**w-1)
                equal(tree,{"exact":str(p)},("tree",h,w,e));counts["tree_exact"]+=1
                if h<=4:
                    scopes=tuple(combinations(range(h),w))
                    sym=exchangeable(h,w,e)
                    explicit=direct(n,s,scopes,h,e)
                    if explicit["exact"] is None:
                        assert abs(explicit["score"]-float(F(sym["exact"])))<1e-8
                        counts["exchangeable_direct_numeric"]+=1
                    else:
                        equal(explicit,sym,("orbits",h,w,e))
                        counts["exchangeable_direct"]+=1
    for h in range(2,65):
        p=F(1,h+1+(h%2==0))
        equal(exchangeable(h,2,1),{"exact":str(p)},("pair perfect",h));counts["perfect_pair"]+=1
    for e in (2,3,4,10,F(5,2)):
        for h in range(int(2*e+3)+1,65,4):
            p,k=pair_bound(h,e)
            assert F(h+1,2)<=k<=F(e*h+1)/F(e+1)
            equal(exchangeable(h,2,e),{"exact":str(p)},("pair formula",h,e));counts["finite_pair"]+=1
    print(counts);print("PASS: all cross-checks; explicit orbit numeric-only solves identified separately")
if __name__=="__main__":main()
