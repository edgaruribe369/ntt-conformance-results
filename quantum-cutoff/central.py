"""Finite numerical distances for labelled qubit measurements.

Uses long-double binomial recurrences and a piecewise linear optimization.
No normal approximation to the objective is used. The normal quantile
only seeds the candidate rank window, whose endpoints are checked.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import numpy as np

R = np.longdouble
ONE = R(1)
HALF = ONE/2
ROOT2 = np.sqrt(R(2))


def law(n, p, width):
    """Normalized weights around np. Excluded probability <= 2 exp(-2 width^2)."""
    lo = max(0, int(np.floor(n*p-width*np.sqrt(R(n)))))
    hi = min(n, int(np.ceil(n*p+width*np.sqrt(R(n)))))
    m = int(np.floor((n+1)*p))
    left = np.arange(m,lo,-1,dtype=R)
    right = np.arange(m+1,hi+1,dtype=R)
    down = left*(1-p)/((n-left+1)*p)
    up = (n+1-right)*p/(right*(1-p))
    a = np.r_[np.cumprod(down)[::-1],ONE,np.cumprod(up)]
    return np.arange(lo,hi+1), a/a.sum()


def single(k, p, j, width):
    """CDF through j and probability at j."""
    grid, prob = law(k,p,width)
    idx = j-grid[0]
    if not 0<=idx<len(grid):
        raise ArithmeticError("Enlarge truncation width")
    return prob[:idx+1].sum(), prob[idx]


def anchors(k, j, p, width):
    """Binomial CDF and mass along j(k) using Pascal recursion."""
    f0,a0 = single(int(k[0]),p,int(j[0]),width)
    rising = np.diff(j)
    assert np.all((rising==0)|(rising==1))
    K,J = k[1:].astype(R), j[1:].astype(R)
    ratio = K*np.where(rising,p,1-p)/np.where(rising,J,K-J)
    pmf = np.r_[a0,a0*np.cumprod(ratio)]
    diff = np.where(rising,pmf[1:]*(K-J)/K,-p*pmf[:-1])
    cdf = np.r_[f0,f0+np.cumsum(diff)]
    return cdf,pmf


def shells(k,j,p,width,h):
    """Expand anchor CDF and mass over nearby ranks in each row."""
    mid,atom = anchors(k,j,p,width)
    cdf = np.empty((2*h+1,len(k)),dtype=R)
    mass = np.empty_like(cdf)
    cdf[h],mass[h] = mid,atom
    for i in range(1,h+1):
        a,b = h-i,h+i
        m = np.maximum(0,j-i+1).astype(R)
        mass[a] = mass[a+1]*m*(1-p)/((k-m+1)*p)
        cdf[a] = cdf[a+1]-mass[a+1]
        m = np.minimum(k,j+i-1).astype(R)
        mass[b] = mass[b-1]*(k-m)*p/((m+1)*(1-p))
        cdf[b] = cdf[b-1]+mass[b]
    return cdf,mass


def parallel(n,c,width):
    x = c/np.sqrt(R(n))
    k,w = law(n,HALF,width)
    j = np.clip(np.floor(k*HALF-c*np.sqrt(k.astype(R))/(2*ROOT2)),0,k).astype(int)
    for h in (2,4,8,16,32):
        F,f = shells(k,j,HALF,width,h)
        J = j[None,:]+np.arange(-h,h+1)[:,None]
        J = np.clip(J,0,k)
        # Extend each truncated row linearly, then check that the
        # optimizer is within all retained row intervals.
        L = np.exp(k*np.log1p(-4*x*x)/2+(k-2*J)*np.arctanh(2*x))
        slope = np.sum(w*(L[0]-1))
        jumps = ((L[:-1]-L[1:])*w).ravel()
        points = F[:-1].ravel()
        order = np.argsort(points)
        idx = np.searchsorted(np.cumsum(jumps[order]),slope)
        if slope<=0 or idx>=len(order):
            continue
        q = points[order[idx]]
        if q<=np.max(F[0]-f[0]) or q>=np.min(F[-1]):
            continue
        cols = np.arange(len(k))
        rows = (F<q).sum(axis=0)
        B,_ = shells(k,j,HALF-x,width,h)
        answer = np.sum(w*(B[rows,cols]+(q-F[rows,cols])*L[rows,cols]-q))
        return answer,q
    raise ArithmeticError("Enlarge rank window")


def scores(n,c,width=6):
    """Distances and maximizing list fraction for x=c/sqrt(n)."""
    if n<1 or width<5:
        raise ValueError("Require n>=1 and width>=5")
    c = R(c)
    x = c/np.sqrt(R(n))
    if not 0<x<HALF:
        raise ValueError("Require 0 < c/sqrt(n) < 1/2")
    d,q = parallel(n,c,width)
    r = ROOT2*x
    j = int(np.floor(n*HALF+n*np.log1p(-r*r)/(4*np.arctanh(r))))
    e = single(n,(1-r)/2,j,width)[0]-single(n,HALF,j,width)[0]
    return d,e,q


if __name__=='__main__':
    print("n,c,parallel,perpendicular,q,n_gap")
    for c in (0.2,0.5,1.0,2.0):
        for base in (10_000,100_000,1_000_000):
            for n in (base,base+1):
                d,e,q = scores(n,c)
                print(f"{n},{c},{d:.14f},{e:.14f},{q:.12f},{n*(d-e):.10f}")
