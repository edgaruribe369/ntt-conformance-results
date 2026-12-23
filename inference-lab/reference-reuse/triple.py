# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Three binary requests and three fresh references per group. 1 means low."""
from collections import deque
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import comb,lcm
from random import SystemRandom

def hg(n,i,k,j):
    if not 0<=j<=i or not 0<=k-j<=n-i:return F(0)
    return F(comb(i,j)*comb(n-i,k-j),comb(n,k))

def law(i,j,k):
    if i==j==1:return F([2,7,0,0][k],9)
    if i==j==2:return F([2,9,25,0][k],36)
    return F(int(k==min(i,j)))

def distributions(a,I,J):
    """Condition on the combined totals. The observed low counts and target."""
    b=3-a
    g=list(product(range(a+1),range(b+1)))
    h=[sum(hg(3+a,I,3,i)*hg(3+b,J,3,j)*law(i,j,k)
           for i,j in product(range(4),repeat=2)) for k in range(4)]
    x={(r,s):hg(3+a,I,a,r)*hg(3+b,J,b,s) for r,s in g}
    y={(r,s):h[r+s]*hg(3,r+s,a,r) for r,s in g}
    if sum(x.values())!=1 or sum(y.values())!=1:raise ArithmeticError("mass")
    return x,y

@lru_cache(None)
def plan(a,I,J):
    """Conditional probabilities from an exact finite transport plan."""
    x,y=distributions(a,I,J)
    res={}
    def edge(i,j,c):
        res.setdefault(i,{})[j]=c
        res.setdefault(j,{})[i]=F(0)
    for u in x:edge('start',('x',u),x[u])
    for v in y:edge(('y',v),'end',y[v])
    for u,v in product(x,y):
        if u[0]>=v[0] and u[1]>=v[1]:edge(('x',u),('y',v),F(1))
    while True:
        stack=deque(['start'])
        par={'start':None}
        while stack and 'end' not in par:
            i=stack.popleft()
            for j,c in res[i].items():
                if c and j not in par:
                    par[j]=i
                    stack.append(j)
        if 'end' not in par:break
        path=[]
        j='end'
        while j!='start':
            path.append((par[j],j))
            j=par[j]
        w=min(res[i][j] for i,j in path)
        for i,j in path:
            res[i][j]-=w
            res[j][i]+=w
    if any(res['start'].values()):raise ArithmeticError("no feasible plan")
    ans={u:{v:res[('y',v)].get(('x',u),F(0))/x[u] for v in y} for u in x if x[u]}
    for v in y:
        if sum(ans[u][v]*x[u] for u in ans)!=y[v]:raise ArithmeticError("output")
    for u,row in ans.items():
        if sum(row.values())!=1 or min(row.values())<0:raise ArithmeticError("row")
    return ans

def release(labels,live,refs_a,refs_b,rng=None):
    """A or B labels. Each bit array holds three observations. Use private
    randomness. A seeded generator is for repeatable tests only.
    """
    if len(labels)!=3 or any(g not in ('A','B') for g in labels):
        raise ValueError("three labels required")
    for v in (live,refs_a,refs_b):
        if len(v)!=3 or not all(type(x) is int and x in (0,1) for x in v):
            raise ValueError("three binary observations required")
    if rng is None:rng=SystemRandom()
    slots=[[i for i in range(3) if labels[i]==g and live[i]] for g in ('A','B')]
    r,s=map(len,slots)
    row=plan(labels.count('A'),sum(refs_a)+r,sum(refs_b)+s)[r,s]
    den=lcm(*(v.denominator for v in row.values()))
    draw=rng.randrange(den)
    for counts,w in row.items():
        draw-=int(den*w)
        if draw<0:
            out=[0,0,0]
            for block,m in zip(slots,counts):
                for pos in rng.sample(block,m):out[pos]=1
            return tuple(out)
    raise ArithmeticError("conditional sampler")
