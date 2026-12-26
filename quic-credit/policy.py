"""Exact pre-feedback regret under hidden demand. No network operations."""
# SPDX-License-Identifier: MIT
from fractions import Fraction as F

def retained(base,demands,price):
    ds=set(demands)
    if not ds or price<=0 or any(d is not None and d<base for d in ds):
        raise ValueError("need at least one demand, valid byte totals and positive penalty")
    xs={d for d in ds if d is not None and d<base+price}
    if len(xs)<len(ds):
        xs.add(base)
    return sorted(xs)

def solve(base,demands,price,r=None):
    """Return (worst expected regret, {absolute UDP bytes: probability}).
    The penalty is in equivalent bytes. None means an unfit demand.
    """
    if r is not None and (type(r) is not int or r<=0):
        raise ValueError('positive integer support required')
    L=F(price)
    b=retained(base,demands,L)
    n=len(b)
    y=b[1:]+[b[0]+L]
    if r is None or r>=n:
        p={v:F(w-v,L) for v,w in zip(b,y)}
        return sum((v-b[0])*w for v,w in p.items()),p
    best=None
    for end in range(n):
        z=b[0]+L-y[end]
        # Prefix CDF bound saturates at each selected support point.
        cdf=[F(z+v-b[0],L) for v in y[:end+1]]
        prev=[(F(0),(j,)) for j in range(end+1)]
        for k in range(2,min(r,end+1)+1):
            now=[None]*(k-1)
            for j in range(k-1,end+1):
                now.append(max((prev[i][0]+(b[j]-b[i])*cdf[i],prev[i][1]+(j,))
                               for i in range(k-2,j)))
            prev=now
        obj=z+(b[end]-b[0])-prev[end][0]
        if best is None or obj<best[0]:
            p={}
            last=0
            for j in prev[end][1]:
                p[b[j]]=cdf[j]-last
                last=cdf[j]
            best=obj,p
    return best

def evaluate(base,ds,price,p):
    """Maximum expected regret in the original game, including unfit cases."""
    return max(sum(w*(b+(price if d is None or b<d else 0))
                   for b,w in p.items())-min(base+price,d if d is not None else base+price)
               for d in ds)
