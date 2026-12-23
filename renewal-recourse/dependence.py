# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact cut checks and rational brackets for the dependence extension."""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt, asinh, asin, sqrt
import json
from recourse import optimum, require


def finite(m,d,mass):
    # Each row/column sum is m. Expand integer weights as repeated old pairs.
    require(all(sum(row)==m for row in mass) and
            all(sum(col)==m for col in zip(*mass)), 'marginals')
    goods = [(i,j) for j in range(m) for i in range(min(m,j+d+1))
             for _ in range(mass[i][j])]
    cuts = range(m-d+1)
    load = [0]*len(cuts)
    total = 0
    for i,j in goods:
        active = [t for t in cuts if i-d<t<=j]
        if all(load[t]<d*m for t in active):
            for t in active:
                load[t] += 1
            total += 1
    dual = min(n*d*m+sum(not any(i-d<t<=j for t in ts) for i,j in goods)
               for n in range(len(cuts)+1) for ts in combinations(cuts,n))
    require(dual==total,'cut identity')


def dependence_checks():
    count=0
    for m in range(2,10):
        for d in range(m+1):
            for step in range(m):
                mass=[[sum((i+t*step)%m==j for t in range(m))
                       for j in range(m)] for i in range(m)]
                finite(m,d,mass)
                count+=1
    return count


def density_bounds(rho,m):
    # c(z,w-s)=1+rho*(2z-1)*(2(w-s)-1). Each extremum is at a corner.
    # s=2/m^4 makes sqrt(2s) rational. Round square roots outwards.
    s=F(2,m**4)
    b=(1-s)/m
    lo,hi=F(0),F(0)
    unit=10**12
    for j in range(m):
        v=[1+rho*(2*(s+b*k)-1)*(2*b*l-1)
           for k in (j,j+1) for l in (j,j+1)]
        lo+=F(isqrt(int(min(v)*unit**2)),unit)
        hi+=F(isqrt(int(max(v)*unit**2))+1,unit)
    err=F(m+1,m*m)
    lo,hi=b*lo-err,b*hi+err
    if rho==0:
        exact = optimum(s)[0]*F(m*m,2)
        require(lo<=exact<=hi,'independence')
    r=float(rho)
    limit=1 if not r else (sqrt(1+r)+(asinh(sqrt(r))/sqrt(r)
                           if r>0 else asin(sqrt(-r))/sqrt(-r)))/2
    return dict(rho=rho,m=m,s=str(s),lo=str(lo),hi=str(hi),
                limit_estimate=round(limit,8))

def circular(alpha,s,exhaustive=False):
    """Evaluate the rotational law exactly for nonnegative integer alpha."""
    require(type(alpha) is int and alpha>=0 and 0<s<F(1,2),'parameters')
    a=F(2**alpha,alpha+2)
    cap=int(1/s)+1
    def objective(p):
        y=(1+s)/p-s
        outer=(alpha+1)*a*s**(alpha+2)
        integral=a*y**(alpha+2)+2**alpha*y*s**(alpha+1)+outer
        return (p-1)*s+p*integral-2*outer
    # p=1 is dominated by p=2. The perspective p*J(length/p)
    # is convex, so successive differences are nondecreasing.
    lo,hi=2,cap
    while lo<hi:
        mid=(lo+hi)//2
        if objective(mid+1)<objective(mid):
            lo=mid+1
        else:
            hi=mid
    val=objective(lo)
    if exhaustive:
        require((val,lo)==min((objective(j),j) for j in range(2,cap+1)),
                'minimizing cell count')
    if alpha==0:
        require(val==optimum(s)[0],'independent circular law')
    lead=(alpha+2)/(alpha+1)*float((alpha+1)*a)**(1/(alpha+2))
    factor=lead*float(s)**((alpha+1)/(alpha+2))
    return dict(alpha=alpha,s=str(s),retention=str(val),cells=lo,
                ratio_to_leading_term_estimate=round(float(val)/factor,8))


if __name__=='__main__':
    n=0
    for a in range(4):
        for k in range(3,101):
            circular(a,F(1,k),True)
            n+=1
    print(json.dumps({
        'scope':'constructed laws only, exact bounds and values, approximate limits and ratios',
        'finite_laws_and_slacks':dependence_checks(),
        'circular_minimization_checks':n,
        'bilinear_R_divided_by_sqrt_2s':[
            density_bounds(r,m) for r in (-1,0,1) for m in (10,100,1000)],
        'circular_R':[
            circular(a,F(1,10**k)) for a in (0,1,2) for k in (8,16,24)]
    },indent=2))

