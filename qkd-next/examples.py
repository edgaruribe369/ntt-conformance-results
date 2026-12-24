# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Nontrivial boundary cases and exact cycle witnesses."""
from relay import graph, solve, minimum, simulate, report_certificate
from test import oracle
from itertools import product
import json

def arbitrary_family():
    for n in range(2,41):
        d=[2 if j%2==0 else 0 for j in range(2*n-1)]
        g=[[0]*(len(d)-1),[1]*(len(d)-1)]
        # Pooled total permits every interval with base caps=1,1.
        assert all(sum(d[i:j])<=2+j-i-1
                   for i in range(len(d)) for j in range(i+1,len(d)+1))
        # With B limited to one unit, A must handle at least one per active slot.
        # Check exact boundary in the difference graph.
        assert solve(graph(d,[n-1,1],'AB',[g]),0)[0] is None
        x=solve(graph(d,[n,1],'AB',[g]),0)[0]
        assert x is not None and simulate(d,[n,1],'AB',[g],0,x)

def recourse():
    d=[0,1,2]; sc=[[[0,0],[0,1]],[[0,1],[0,0]]]
    solo=[minimum(graph(d,[1,1],'AB',[s]))[0] for s in sc]
    g=graph(d,[1,1],'AB',sc)
    ans=minimum(g)
    assert solo==[0,0] and ans[0]==1
    return report_certificate(g,ans)

def fractional():
    d=[1,2,2];sc=[[[2,0],[0,2]]]
    # Twice the continuous quantities to use integer simulation.
    assert simulate([2*z for z in d],[1,4],'AB',[[[4,0],[0,4]]],0,[1,1,0])
    # Integer joint capacity minimum (small witness, exhaustive).
    choices=[(a,b) for a,b in product(range(6),repeat=2)
             if oracle(d,[a,b],'AB',sc,0,[0]*3,d)]
    assert min(a+b for a,b in choices)==3
    # Every candidate below 2.5 contradicts summed inequalities in paper.
    return dict(continuous=[0.5,2],integer_sum=3,integer_witness=min(choices,key=lambda z:sum(z)))

if __name__=='__main__':
    arbitrary_family()
    print(json.dumps(dict(checked_family=39,recourse=recourse(),fractional=fractional()),indent=2))
