# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Joint binary decisions with n fixed references and T live requests.
Check the maximum expected total of low releases at p=q=1/2, with joint
parity for every pair of input laws. Small finite optimization only.
"""
from math import comb
from fractions import Fraction as F
from itertools import product
import json
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import linprog

def solve(n,t):
    m=1<<t
    grid=range(n+1)
    # A column is a conditional action for a label mask, reference counts
    # and live mask. Only submasks of the live low mask can be released.
    rows={}; rhs=[]; entries=[]; obj=[]
    def add(idx,b,c,v):
        if idx not in rows:
            rows[idx]=len(rows)
            rhs.append(b)
        entries.append((rows[idx],c,v))
    for lab in range(m):
        a=lab.bit_count()
        for r,s,x in product(grid,grid,range(m)):
            h=(lab&x).bit_count()
            k=x.bit_count()-h
            weight=comb(n,r)*comb(n,s)
            y=x
            while True:
                c=len(obj)
                obj.append(weight*y.bit_count())
                add((0,lab,r,s,x),1,c,1)
                if y:
                    # Homogenize to degree (n+t,n+t) with unused draws.
                    # Compare each label mask against the next along a chain.
                    for i,j in product(range(t-a+1),range(a+1)):
                        coeff=weight*comb(t-a,i)*comb(a,j)
                        if lab>0:add((1,lab-1,y,r+h+i,s+k+j),0,c,-coeff)
                        if lab<m-1:add((1,lab,y,r+h+i,s+k+j),0,c,coeff)
                if y==0:break
                y=(y-1)&x
    ri,ci,vs=zip(*entries)
    A=coo_matrix((vs,(ri,ci)),shape=(len(rows),len(obj))).tocsc()
    sol=linprog(-np.array(obj),A_eq=A,b_eq=rhs,method='highs-ds')
    if not sol.success: raise ArithmeticError('optimization')
    primal=[F(float(v)).limit_denominator(1000000) for v in sol.x]
    dual=[F(float(-v)).limit_denominator(1000000) for v in sol.eqlin.marginals]
    def dot(a,b):return sum(x*y for x,y in zip(a,b))
    v=dot(primal,obj)
    pr=[0]*len(rows)
    du=[0]*len(obj)
    for i,j,w in entries:
        pr[i]+=w*primal[j]
        du[j]+=w*dual[i]
    if min(primal)<0 or pr!=rhs or any(x<y for x,y in zip(du,obj)) or v!=dot(dual,rhs):
        raise ArithmeticError('rational certificate')
    opt=v/(m*2**(2*n+t))
    base=F(min(n,t),4)
    bound=sum(F(comb(n,r)*comb(t,h)*min(r,h),2**(n+t)) for r in grid for h in range(t+1))
    if not base<=opt<=bound or (n==1 and base!=opt): raise ArithmeticError("bounds")
    return dict(n=n,T=t,variables=len(obj),rows=len(rows),distinct=str(base),
                optimum=str(opt),upper=str(bound))

if __name__=="__main__":
    print(json.dumps([solve(n,t) for n,t in [(1,1),(1,2),(1,3),(2,1),(2,2),(2,3),(3,1),(3,2),(3,3)]],indent=2))
