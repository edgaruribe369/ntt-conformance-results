"""Validate exact repairs against an exhaustive convex support computation."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from functools import lru_cache
from math import sqrt

import numpy as np


def maximize(function, lo, hi):
    """Maximize a 1D concave function on a compact interval."""
    a, b = lo, hi
    for _ in range(65):
        c = (2*a+b)/3
        e = (a+2*b)/3
        if function(c) < function(e):
            a = c
        else:
            b = e
    return max(function(lo), function(hi), function((a+b)/2))


def occupations(total, d, least=1):
    if d == 1:
        if total >= least:
            yield (total,)
        return
    for first in range(least,total//d+1):
        for tail in occupations(total-first,d-1,first):
            yield (first,)+tail


@lru_cache
def blocks(d,k):
    rows = np.array(tuple(occupations(k+d-1,d)),float)
    diagonal = np.eye(d)[None,:,:]*rows[:,None,:]
    roots = np.sqrt(rows)
    rank_one = roots[:,None,:]*roots[:,:,None]
    return diagonal, rank_one


def support(d,k,a,b):
    diagonal, rank_one = blocks(d,k)
    return max(0., np.max(np.linalg.eigvalsh(a*diagonal + b*rank_one/d)))/k


def lower(d,k,p):
    if p in (0.,1.):
        return p/d
    return maximize(lambda a:a*p-support(d,k,a,-1.),0., max(3., 4/sqrt(1-p)))


def upper(d,k,p):
    length = k+d-1
    balanced = np.array([length//d]*(d-length%d)+[length//d+1]*(length%d))
    low = d/np.sum(1/balanced)
    mid = np.sum(balanced**2)/length
    end = (k*k+d-1)/length
    scaled = p*k
    if scaled <= low:
        return p
    if scaled <= mid:
        n = length//d
        h = length%d
        s = scaled-n
        return (sqrt((d-h)*n*(1-s))+sqrt(h*(n+1)*s))**2/(d*k)
    if scaled <= end:
        return length/(d*k)
    s = (scaled-1)/(k-1)
    return (sqrt(k*s)+sqrt((d-1)*(1-s)))**2/(d*k)


def formula(d,k,p,x):
    top = upper(d,k,p)
    length = k+d-1
    a = k*(d-1)
    if x>top:
        peak = length/(d*k)
        end = (k*k+d-1)/(k*length)
        if p<=end:
            return x-top
        if x-peak>=p-end:
            return x-peak
        t = d*k*(p-x)
        s = ((sqrt(a*t)+sqrt(a+1-t))/(a+1))**2
        return p-(1+(k-1)*s)/k
    bottom = lower(d,k,p)
    if x>=bottom:
        return 0.
    s_star = a/(a+1)
    q_star = (1+(k-1)*s_star)/k
    x_star = (k-1)**2*(d-1)/(d*k*(a+1))
    if p<=q_star:
        return bottom-x
    if x<=x_star:
        return p-q_star+x_star-x
    t = d*k*x
    s = ((sqrt(k*t)+sqrt((d-1)*(length-t)))/length)**2
    return p-(1+(k-1)*s)/k


def dual_distance(d,k,p,x):
    points = ((1.,-1.), (1.,0.), (0.,1.), (-1.,1.), (-1.,0.), (0.,-1.))
    best = 0.
    for start,end in zip(points,points[1:]+points[:1]):
        def gain(t):
            a = start[0]+t*(end[0]-start[0])
            b = start[1]+t*(end[1]-start[1])
            return a*p+b*x-support(d,k,a,b)
        best = max(best,maximize(gain,0.,1.))
    return best


def main():
    rng = np.random.default_rng(34128)
    tested = 0
    largest = 0.
    for d in range(2,7):
        for k in range(2,9):
            for p,x in zip(rng.uniform(.01,1.,20), rng.uniform(0,1,20)):
                x *= p
                error = abs(formula(d,k,p,x)-dual_distance(d,k,p,x))
                largest = max(largest,error)
                assert error < 4e-10,(d,k,p,x,error)
                tested += 1
    for x in (131/300,6/25):
        assert abs(formula(3,2,1.,x)-.01) < 1e-14
        assert abs(dual_distance(3,2,1.,x)-.01) < 1e-13
    print(f"{tested} full occupation-support projections passed, max error {largest:.2g}")
    print("Two exact one-percent qutrit repairs verified")


if __name__=="__main__":
    main()
