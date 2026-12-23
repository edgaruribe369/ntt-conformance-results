# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exhaustive checks of conditional transcript laws on small ordered blocks."""
from collections import defaultdict,Counter
from fractions import Fraction as F
from itertools import permutations,product,combinations_with_replacement
from math import factorial,comb
from random import Random
from padding import first_free,conditioned,shape
import json

def check(v,s):
    if not v: raise ArithmeticError(s)

def test(n,b):
    orders=list(permutations(range(n)))
    label_vectors=list(product(range(2),repeat=b))
    output=Counter()
    joints=[Counter() for v in label_vectors]
    for path in product(orders,repeat=b):
        used=set()
        ys=[]
        for order in path:
            stop=first_free(order,used)
            ys.append(max(order[:stop+1]))
            used.add(order[stop])
        output[tuple(ys)]+=1
        for labels,counts in zip(label_vectors,joints):
            live=defaultdict(set)
            rs=[]
            for g,order in zip(labels,path):
                r=order[first_free(order,live[g])]
                live[g].add(r)
                rs.append(r)
            check(all(r<=y for r,y in zip(rs,ys)),'downward')
            counts[tuple(rs)]+=1
    formulas=0
    for i in range(b):
        for h in range(1,n):
            tail=sum(w for y,w in output.items() if y[i]>=n-h)
            # n-h low ranks. Of i previously occupied ranks, j are low.
            law=sum(F(comb(n-h,j)*comb(h,i-j),comb(n,i))*F(h,n-j)
                    for j in range(0,min(n-h,i)+1))
            check(law==F(tail,len(orders)**b),'prefix formula')
            formulas+=1
    for labels,joint in zip(label_vectors,joints):
        required=1
        for frequency in Counter(labels).values():
            required*=factorial(n)//factorial(n-frequency)
        check(len(joint)==required and len(set(joint.values()))==1,'input injection')
    # For each occupied set and observed live rank, the inverse sampler must
    # produce all and only correct permutations with exactly equal multiplicity.
    inverse=0
    for subset in range((1<<n)-1):
        used={j for j in range(n) if subset>>j&1}
        for r in set(range(n))-used:
            mapped=Counter(tuple(conditioned(list(order),used,r)) for order in orders)
            want={order for order in orders if order[first_free(order,used)]==r}
            check(set(mapped)==want and set(mapped.values())=={n-len(used)},'inverse')
            inverse+=1
    # Reconstruct the conditional direction from all injected input ranks,
    # including the output transcript. All label sequences must agree.
    for labels,joint in zip(label_vectors,joints):
        result=Counter()
        for ranks in joint:
            live=defaultdict(set)
            allowed=[]
            for g,r in zip(labels,ranks):
                allowed.append([o for o in orders if o[first_free(o,live[g])]==r])
                live[g].add(r)
            for path in product(*allowed):
                used=set()
                ys=[]
                for order in path:
                    i=first_free(order,used)
                    ys.append(max(order[:i+1]))
                    used.add(order[i])
                result[tuple(ys)]+=1
        check(result==output,'ordered law differs')
    return dict(n=n,b=b,paths=len(orders)**b,labels=len(label_vectors),inverse_checks=inverse,formula_checks=formulas,
                label_path_checks=len(orders)**b*len(label_vectors),possible_outputs=len(output))

def regression():
    rng=Random(1234)
    trials=0
    for n in [2,4,8,16]:
        for k in [2,3,10]:
            for step in range(60):
                X=[[rng.randrange(1,6) for _ in range(n)] for _ in range(k)]
                same=bool(step%2)
                labels=[rng.randrange(k)]*n if same else [rng.randrange(k) for _ in range(n)]
                y=shape(X,labels,rng,same_group_design=same)
                before=Counter()
                for g,v in zip(labels,y):
                    check(X[g][before[g]]<=v<=5,'bad count')
                    before[g]+=1
                if same:
                    check(sorted(y)==[max(a) for a in zip(*map(sorted,X))],'histogram')
                trials+=1
    return trials

if __name__=='__main__':
    print(json.dumps(dict(exact=[test(*p) for p in [(2,2),(3,2),(3,3),(4,2),(4,3)]],
                          replay_trials=regression()),indent=2))
