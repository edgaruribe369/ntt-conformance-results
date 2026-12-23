# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Brute force all labeled choices on rosters up to five seats (up to renaming)."""
import itertools,json
from policy import verify_plan,minimum,plan,check,examples
from inventory import summary,HERE

def subs(s):
    return [set(t) for k in range(len(s)+1) for t in itertools.combinations(s,k)]

def brute():
    totals=possible=designs=rosters=0
    for n in range(6):
        for d in range(n+1):
            for c in range(d,n+1):
                C=set(range(c))
                P=set(range(d))|set(range(c,n))
                rosters+=1
                pairs=[(x,y) for x in subs(C) for y in subs(P)]
                designs+=len(pairs)
                for f in (0,1):
                    scores={}
                    for x,y in pairs:
                        dims=[max(0,k-f) for k in (len(x),len(y),len(x&y),len(x|y))]
                        costs=(64*len(x)+3309*len(y),3309*len(x)+64*len(y))
                        for req in itertools.product(*(range(k+1) for k in dims)):
                            cur=scores.get(req,costs)
                            scores[req]=(min(cur[0],costs[0]),min(cur[1],costs[1]))
                    for req in itertools.product(range(n+2),repeat=4):
                        totals+=1
                        found=plan(C,P,req,f)
                        check((found is not None)==(req in scores))
                        if found is not None:
                            possible+=1
                            check(verify_plan(*found,req,f))
                            for j,rates in enumerate(((64,3309),(3309,64))):
                                ans=minimum(c,len(P),d,req,f,rates)
                                check(ans['bytes']==scores[req][j])
    return dict(rosters=rosters,designs=designs,cases=totals,feasible=possible)
if __name__=='__main__':
    load=lambda name:json.loads((HERE/(name+'.json')).read_text())
    check(summary(load('windows'))==load('inventory'))
    check(examples()==load('plans'))
    print(json.dumps(brute(),indent=2))
