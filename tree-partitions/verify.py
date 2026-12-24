# SPDX-License-Identifier: MIT
"""Exhaustive small-instance tests, independent explicit subset enumeration."""
from planner import plan,oracle,route
from mixed import plan as mix,oracle as mixoracle
import random,csv,json,time,sys
from pathlib import Path

def rand_tree(r,n):
    child={i:[] for i in range(2*n)}
    for i in range(1,n):child[r.randrange(i)].append(i)
    for i in range(n):child[i].append(i+n)
    return child,{i:r.randrange(0,10) for i in child if i!=0},set(range(n,2*n))

def main():
    r=random.Random(4482)
    for _ in range(2000):
        n=r.randint(1,11)
        child,w,ends=rand_tree(r,n)
        A=r.randint(5,100);h=r.randint(1,30)
        F=[0,A+h,A+2*h+r.randint(0,3),A+3*h+3+r.randint(0,3)]
        for cap in [2,3]:
            x=plan(child,w,ends,0,F,cap)[0]; y=oracle(child,w,ends,0,F,cap)
            assert x==y,(child,w,F,x,y)
        # independently enforce two policy domains (disjoint supported endpoints)
        domains={0:set(),1:set()}
        for i in ends:domains[r.randrange(2)].add(i)
        for e in domains.values():
            assert plan(child,w,e,0,F)[0]==oracle(child,w,e,0,F,3)
    print("8000 optimized-planner tests passed (4000 unrestricted, 4000 disjoint domain subproblems).")
    for _ in range(500):
        n=r.randint(1,8)
        child,w,ends=rand_tree(r,n)
        t={i:r.randrange(2) for i in ends}
        # arbitrary positive sizes, not necessarily monotone, with optional
        # forbidden mixed compositions (each type singleton always allowed).
        F={(i,j):r.randint(1,100) for i in range(4) for j in range(4-i)
           if i+j==1 or i+j>1 and r.random()>.2}
        x,g=mix(child,w,t,0,F);y,chk=mixoracle(child,w,t,0,F)
        assert x==y==chk(g),(child,w,t,F,x,y,g)
    print("500 mixed-type instances: exact optimum and explicit witness independently checked.")
    # Measured boundary counterexample in previous paper.
    child={0:[1],1:[2,3],2:[],3:[4,5],4:[],5:[]}
    w={1:33,2:1,3:1218,4:1,5:1}; e={2,4,5}
    F=[0,64805,66512,68216]
    assert plan(child,w,e,0,F,3)[0]==164475090-85542864
    assert plan(child,w,e,0,F,2)[0]==164475090-85542906
    print("Exact measured DER 42-byte-weight reversal recovered.")
if __name__=="__main__":main()
