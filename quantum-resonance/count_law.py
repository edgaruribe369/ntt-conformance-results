"""Numerical check of the two count laws on a one-strength profile.

The true length is the nominal length plus a symmetric discrete normal
offset with limiting standard deviation 0.4 in sqrt(n) units. Offset
parity has probabilities (0.75,0.25). The label is deterministic.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import math
import numpy as np
from finite import fair, grid, Q
from profile import Phase, smooth, PI

c, width, xi = 2., .4, .5


def finite(n):
    sd = width*math.sqrt(n)
    end = math.floor(math.log(n)*math.sqrt(n))
    offset = np.arange(-end,end+1)
    prob = np.exp(-.5*(offset.astype(Q)/sd)**2)
    for bit in (0,1):
        mask = (offset%2 == bit)
        prob[mask] *= (.5 + (.5-bit)*xi)/prob[mask].sum()
    b = Q(c)/np.sqrt(Q(n))
    t, h = np.arctanh(b), np.log1p(-b*b)/2
    edges, drops = [], []
    separate, slope, base = Q(0), Q(0), Q(0)
    # Retain only the breaks around the optimum for the joint curve.
    lo, hi = Q('.1'), Q('.23')
    for k,p in zip(n+offset,prob):
        a = grid(k,k%2,k*b+12*math.sqrt(k))
        f = fair(k,a)[::-1]
        s = np.expm1(a[::-1]*t+k*h)
        separate += p*sum_positive(f,s)
        x = f.cumsum()
        i,j = np.searchsorted(x,[lo,hi])
        base += p*(f[:i] @ s[:i] + (lo-(x[i-1] if i else 0))*s[i])
        slope += p*s[i]
        edges.append(x[i:j])
        drops.append(p*(s[i:j]-s[i+1:j+1]))
    order = np.argsort(np.concatenate(edges))
    z = np.r_[lo,np.concatenate(edges)[order],hi]
    slopes = np.r_[slope,slope-np.cumsum(np.concatenate(drops)[order])]
    assert slopes[0]>0>slopes[-1]
    joint = base+sum_positive(np.diff(z),slopes)
    assert joint <= separate+1.e-14
    return np.array([separate,joint])


def sum_positive(weight,slope):
    return weight @ np.maximum(slope,0)


def asymptotic(n):
    phase = math.sqrt(n)-n%2
    j = np.arange(1,30)
    odd = np.where(j%2,xi,1)
    g = -2*np.exp(-.5*(PI*width*j)**2)/(PI*j)**2
    m = np.sum(odd*g*np.cos(PI*j*phase))
    p = Phase(width/2,0,size=65536)
    p.P = .75*p.P+.25*np.roll(p.P,len(p.P)//2)
    return smooth(c,1)+np.array([m-width**2*(1/8+c*c/32),
                                 p(phase)-width**2*(1/8+c*c/16)])


if __name__ == "__main__":
    print("n,matched_scaled,joint_scaled,matched_prediction,joint_prediction,max_residual")
    last = 1.
    for m in (1600,6400,25600):
        worst = 0.
        for n in (m,m+1):
            emp = (finite(n)-math.erf(c/math.sqrt(8)))*n*math.sqrt(2*PI)*math.exp(c*c/8)/c
            pred = asymptotic(n)
            err = max(abs(emp-pred))
            worst = max(worst,err)
            print(n,*(f'{x:.9f}' for x in [*emp,*pred,err]),sep=',')
        assert worst < last
        last = worst
    assert last < .0001
